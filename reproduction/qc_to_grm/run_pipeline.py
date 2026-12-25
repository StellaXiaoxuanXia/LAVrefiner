#!/usr/bin/env python3
"""QC'ed LAV -> frozen refinement -> region/GT QC -> traceback -> CN/GRMs.

Always validate input structure, sample order and the software lock.
Use --verify-input-sha256 to require the archived input bytes. Linux x86_64 only.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
CODE = HERE.parent
ROOT = CODE.parent
GRM_MODELS = ['LAV', 'rLAV', 'rLAV_nLAV']

def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024), b''): h.update(b)
    return h.hexdigest()

def dump(path, data):
    Path(path).write_text(json.dumps(data, indent=2, ensure_ascii=False, default=str)+'\n')

def standardize(x):
    import numpy as np
    x = np.asarray(x, dtype=np.float64).copy()
    with np.errstate(invalid='ignore'):
        means = np.nanmean(x, axis=0)
    means[np.isnan(means)] = 0
    ii = np.where(np.isnan(x))
    x[ii] = means[ii[1]]
    std = x.std(axis=0, ddof=1)
    valid = std > 0
    z = np.zeros_like(x)
    z[:, valid] = (x[:, valid]-x[:, valid].mean(axis=0))/std[valid]
    return z, valid

def save_grm(x, ids, prefix, feature_ids):
    import numpy as np
    z, valid = standardize(x)
    p = int(valid.sum())
    if p == 0: raise ValueError('No variable features for GRM: '+str(prefix))
    g = (z @ z.T)/p
    if not np.isfinite(g).all(): raise ValueError('Nonfinite GRM')
    if not np.allclose(g, g.T, atol=1e-12, rtol=0): raise ValueError('Asymmetric GRM')
    prefix.parent.mkdir(parents=True, exist_ok=True)
    rows, cols = np.tril_indices(len(ids))
    g[rows, cols].astype('<f4').tofile(str(prefix)+'.grm.bin')
    np.full(len(rows), p, dtype='<f4').tofile(str(prefix)+'.grm.N.bin')
    Path(str(prefix)+'.grm.id').write_text(''.join(f'{s}\t{s}\n' for s in ids))
    Path(str(prefix)+'.features.txt').write_text(''.join(str(v)+'\n' for v,ok in zip(feature_ids,valid) if ok))
    return {'features_total':len(feature_ids),'features_variable':p,'samples':len(ids),
            'grm_sha256':digest(str(prefix)+'.grm.bin')}

def prune_by_cn(seq, seq_info, cn, cn_info, threshold=0.05, window=1000000):
    """Historical asymmetric pruning: remove sequence features tagged by CN.

    Unlike PLINK indep-pairwise, CN features themselves are never pruned.
    Historical no-CN chromosome behavior (skip the chromosome) is preserved.
    """
    import numpy as np
    zs, vs = standardize(seq)
    zc, vc = standardize(cn)
    keep = np.zeros(seq.shape[1], dtype=bool)
    maximum = np.full(seq.shape[1], np.nan)
    cc = np.asarray(cn_info['#CHROM'].astype(str))
    cp = np.asarray(cn_info['POS'], dtype=int)
    sc = np.asarray(seq_info['CHR'].astype(str))
    sp = np.asarray(seq_info['POS'], dtype=int)
    for chrom in sorted(set(sc)):
        if not np.any(cc == chrom): continue
        ci = np.where((cc == chrom) & vc)[0]
        si = np.where((sc == chrom) & vs)[0]
        for start in range(0,len(si),1024):
            ix = si[start:start+1024]
            r2 = ((zc[:,ci].T @ zs[:,ix])/(len(seq)-1))**2
            near = np.abs(cp[ci,None]-sp[ix][None,:]) <= window
            hit = np.any(near & (r2 >= threshold), axis=0)
            keep[ix] = ~hit
            maximum[ix] = np.max(np.where(near,r2,0),axis=0) if len(ci) else 0
    return keep, maximum

def main():
    import numpy as np
    import pandas as pd
    import pysam
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--config', required=True, type=Path)
    ap.add_argument('--out', required=True, type=Path)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--verify-input-sha256', action='store_true',
                    help='Also require all eight files to match the historical input SHA-256 manifest')
    a = ap.parse_args()
    if sys.platform != 'linux' or platform.machine() != 'x86_64': ap.error('Use Linux x86_64')
    if a.threads < 1: ap.error('threads must be positive')
    cfg = json.loads(a.config.read_text())
    base = a.config.resolve().parent
    path = lambda s: (base / s).resolve()
    expected_packages={'numpy':'1.24.4','pandas':'2.0.3','pysam':'0.23.3','biopython':'1.83',
                       'click':'8.1.8','tqdm':'4.67.1','Levenshtein':'0.25.1'}
    actual_packages={k:importlib.metadata.version(k) for k in expected_packages}
    if actual_packages != expected_packages: raise RuntimeError('Use the frozen environment: '+str(actual_packages))
    mafft=subprocess.run(['mafft','--version'],capture_output=True,text=True,check=True)
    mafft_version=(mafft.stdout+mafft.stderr).strip()
    if not re.search(r'(?:^|[v\s])7\.526\b',mafft_version): raise RuntimeError('Expected MAFFT 7.526: '+mafft_version)
    # The software lock always includes this launcher and the input validator.
    lock = json.loads((HERE/'software_lock.json').read_text())
    for rel, expected in lock.items():
        if digest(ROOT/rel) != expected: raise RuntimeError('Software hash mismatch: '+rel)
    from input_checks import validate_inputs
    inputs, samples = validate_inputs(cfg, base, a.verify_input_sha256, digest)
    ref = path(cfg['reference'])
    tr_source = path(cfg['tr_annotation'])
    print('Input formats and sample order verified. Historical input SHA-256:',
          'verified' if a.verify_input_sha256 else 'not requested', flush=True)
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    plink = CODE/'bin_linux_x86_64/plink'
    logdir = out/'logs'; logdir.mkdir()
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    commands = []
    def run(cmd, label):
        cmd = list(map(str,cmd))
        print(time.strftime('%F %T'),label,flush=True)
        commands.append({'label':label,'argv':cmd})
        dump(out/'commands.json',commands)
        with (logdir/(label+'.log')).open('w') as f:
            f.write(json.dumps(cmd)+'\n');f.flush()
            subprocess.run(cmd,check=True,stdout=f,stderr=subprocess.STDOUT,env=env)
    dump(out/'run_manifest.json', {'config':cfg,'inputs':inputs,'source_lock':lock,
        'input_sha256_verified':a.verify_input_sha256,
        'adapter_sha256':digest(__file__),'python':sys.version,
        'packages':actual_packages,'mafft_version':mafft_version,'mafft_path':shutil.which('mafft'),
        'sample_count':len(samples),'purpose':cfg.get('purpose'),'slurm_job_id':os.getenv('SLURM_JOB_ID')})
    tr_dir = out/'annotation';tr_dir.mkdir()
    tr = tr_dir/'TR.vcf'
    opener = gzip.open if str(tr_source).endswith('.gz') else open
    with opener(tr_source,'rb') as src, tr.open('wb') as dst: shutil.copyfileobj(src,dst)
    # Each frozen module gets its own index location; do not reuse foreign pickle indexes.
    local_tr = {}
    for tool in ['QC','QC_STR','CN']:
        d = tr_dir/tool; d.mkdir()
        p = d/'TR.vcf'; p.symlink_to(tr)
        local_tr[tool] = p

    def readvcf(p):
        with pysam.VariantFile(str(p)) as vf: return vf.header.copy(), [r.copy() for r in vf]
    def writevcf(p, header, recs):
        with pysam.VariantFile(str(p),'w',header=header) as vf:
            for r in recs:
                r = r.copy(); r.translate(header); vf.write(r)
    def numeric_qc(src,dst):
        header, records = readvcf(src)
        kept = []; stats = collections.Counter()
        for r in records:
            if not r.alts or len(r.alts)!=1: raise ValueError('Only biallelic rLAV supported')
            alleles = []; missing = 0
            for s in r.samples:
                gt = r.samples[s]['GT']
                if len(gt)!=2 or any(x not in (0,1,None) for x in gt): raise ValueError('Non-diploid/invalid GT')
                if None in gt:
                    if gt != (None,None): raise ValueError('Partial missing GT: do not silently change QC semantics')
                    missing += 1
                else: alleles.extend(gt)
            af = sum(alleles)/len(alleles) if alleles else 0
            ok = min(af,1-af)>=0.01 and missing/len(r.samples)<=0.2
            stats['kept' if ok else 'filtered'] += 1
            if ok: kept.append(r)
        writevcf(dst,header,kept)
        dump(Path(str(dst)+'.counts.json'),dict(stats))
    def region_qc(src,dst_dir,prefix,region,label):
        flag,val = ('--exclude','TR') if region=='nonTR' else ('--extract',region)
        stage='QC_STR' if region=='STR' else 'QC'
        run([sys.executable,HERE/'frozen_stage.py',stage,'--vcf',src,'--tr-vcf',local_tr[stage],
             '--out',dst_dir,'--prefix',prefix,flag,val],label)
        return dst_dir/(prefix+'.QC.vcf')
    def to_bed(vcf,prefix,label,gt_qc=False):
        _, records = readvcf(vcf)
        if not records: return None
        cmd=[plink,'--vcf',vcf,'--double-id','--keep-allele-order','--make-bed','--out',prefix,
             '--allow-extra-chr','--allow-no-sex','--threads',a.threads,'--memory','4096']
        if gt_qc: cmd += ['--maf','0.01','--geno','0.2']
        run(cmd,label)
        return prefix
    def merge_bed(left,right,prefix,label):
        if left is None and right is None: return None
        cmd=[plink,'--bfile',left or right]
        if left is not None and right is not None: cmd += ['--bmerge',right]
        cmd += ['--keep-allele-order','--make-bed','--out',prefix,'--allow-extra-chr',
                '--allow-no-sex','--threads',a.threads,'--memory','4096']
        run(cmd,label)
        return prefix
    def raw_matrix(prefix,label):
        if prefix is None: return np.zeros((len(samples),0)),pd.DataFrame(columns=['CHR','ID','CM','POS','A1','A2'])
        run([plink,'--bfile',prefix,'--recode','A','--out',prefix,'--allow-extra-chr','--threads',a.threads,'--memory','4096'],label)
        df=pd.read_csv(str(prefix)+'.raw',sep=r'\s+',dtype={'FID':str,'IID':str})
        assert df.IID.is_unique and set(df.IID)==set(samples)
        df=df.set_index('IID',drop=False).loc[samples]
        bim=pd.read_csv(str(prefix)+'.bim',sep=r'\s+',header=None,names=['CHR','ID','CM','POS','A1','A2'],dtype={'CHR':str})
        names=[x.rsplit('_',1)[0] for x in df.columns[6:]]
        assert names==bim.ID.tolist()
        return df.iloc[:,6:].to_numpy(dtype=float),bim

    summary = {}
    for b in cfg['branches']:
        branch = b['name']; work=out/branch;work.mkdir()
        profile=b['profile']; result=work/'refinement/result'
        run([sys.executable,CODE/'refinement/run_paper_compatible.py','--profile',profile,
             '--vcf',path(b['vcf']),'--ref',ref,'--tr-vcf',tr,'--out',work/'refinement',
             '--threads',a.threads],branch+'_refine')
        rfile,ofile,nfile = (('rSV.vcf','oSV.vcf','nSV.vcf') if profile=='str_stage'
                             else ('rLAV.vcf','oLAV.vcf','nLAV.vcf'))
        rsource=result/rfile
        if profile=='non_str_stage':
            filtered=work/'rLAV.numeric_QC.vcf';numeric_qc(rsource,filtered);rsource=filtered
        # D rows correspond to complete, unfiltered oLAV VCF sequential order.
        oh, originals=readvcf(result/ofile)
        parent_ids=[r.id for r in originals]
        assert len(set(parent_ids))==len(parent_ids)
        mapping={}; cursor=0
        files=sorted((result/'matrix_results').glob('*_D_matrix.csv'),key=lambda p:tuple(map(int,p.name.split('_')[1:3])))
        for p in files:
            d=pd.read_csv(p,index_col=0)
            group=p.name[:-len('_D_matrix.csv')]
            pars=originals[cursor:cursor+len(d)];cursor+=len(d)
            assert len(pars)==len(d) and pars[0].chrom==group.split('_')[1] and pars[0].pos==int(group.split('_')[3]), ('D cursor mismatch',group)
            assert set(np.unique(d.to_numpy())).issubset({0,1})
            for col in d.columns:
                ids=[r.id for r,active in zip(pars,d[col]) if active==1]
                mapping[group+'_'+col]=ids
        assert cursor==len(originals), ('D does not cover all parent rows',cursor,len(originals))
        dump(work/'D_parent_map.json',mapping)
        for region in b['regions']:
            rdir=work/region;rdir.mkdir()
            rqc=region_qc(rsource,rdir,'rLAV',region,branch+'_'+region+'_rQC')
            nqc=region_qc(result/nfile,rdir,'nLAV',region,branch+'_'+region+'_nQC')
            rb=to_bed(rqc,rdir/'rLAV',branch+'_'+region+'_rBED',profile=='str_stage')
            nb=to_bed(nqc,rdir/'nLAV',branch+'_'+region+'_nBED')
            if rb is None: raise RuntimeError('No retained rLAV in '+region)
            retained=pd.read_csv(str(rb)+'.bim',sep=r'\s+',header=None)[1].tolist()
            trace=[]; selected=set()
            for rid in retained:
                if rid not in mapping or not mapping[rid]: raise RuntimeError('Missing D parents: '+rid)
                pars=mapping[rid]; selected.update(pars);trace.append([rid,len(pars),','.join(pars)])
            with (rdir/'traceback.tsv').open('w') as f:
                w=csv.writer(f,delimiter='\t');w.writerow(['rLAV_ID','col_sum','Contributing_LAVs']);w.writerows(trace)
            pv=rdir/'parent_LAV.vcf';writevcf(pv,oh,[r for r in originals if r.id in selected])
            pb=to_bed(pv,rdir/'parent_LAV',branch+'_'+region+'_parentBED')
            lav=merge_bed(pb,nb,rdir/'LAV',branch+'_'+region+'_mergeLAV')
            rn=merge_bed(rb,nb,rdir/'rLAV_nLAV',branch+'_'+region+'_mergeRN')
            matrices={};infos={};grms={}
            for name,prefix in [('LAV',lav),('rLAV',rb),('rLAV_nLAV',rn)]:
                x,info=raw_matrix(prefix,branch+'_'+region+'_'+name+'_raw')
                matrices[name]=x;infos[name]=info
                grms[name]=save_grm(x,samples,rdir/'GRMs'/name,info.ID.tolist())
            if region!='nonTR':
                # Recreate the actual historical PLINK -> VCF -> dosage path.
                run([plink,'--bfile',lav,'--keep-allele-order','--recode','vcf-iid','--out',lav,
                     '--allow-extra-chr','--threads',a.threads,'--memory','4096'],branch+'_'+region+'_CNvcf')
                cn_dir=rdir/'CN'
                run([sys.executable,HERE/'frozen_stage.py','dosage','--vcf',str(lav)+'.vcf',
                     '--tr-vcf',local_tr['CN'],'--out',cn_dir,'--prefix','LAV_'+region,
                     '--threads',a.threads],branch+'_'+region+'_CN')
                cn=pd.read_csv(cn_dir/('LAV_'+region+'.copy_number_exact.tsv'),sep='\t',na_values=['NA','.',''],dtype={'#CHROM':str})
                assert set(samples).issubset(set(cn.columns))
                cn=cn.loc[~cn[samples].isna().all(axis=1)].copy()
                xc=cn[samples].to_numpy(dtype=float).T
                grms['CN']=save_grm(xc,samples,rdir/'GRMs/CN',cn.ID.tolist())
                keep,maxr2=prune_by_cn(matrices['rLAV_nLAV'],infos['rLAV_nLAV'],xc,cn,0.05,1000000)
                pd.DataFrame({'ID':infos['rLAV_nLAV'].ID,'keep':keep,'max_R2_nearby_CN':maxr2}).to_csv(rdir/'pruning.tsv',sep='\t',index=False,na_rep='NA')
                (rdir/'pruned.keep.snplist').write_text(''.join(x+'\n' for x in infos['rLAV_nLAV'].ID[keep]))
                joint=np.hstack([xc,matrices['rLAV_nLAV'][:,keep]])
                grms['CN_rLAV_nLAV']=save_grm(joint,samples,rdir/'GRMs/CN_rLAV_nLAV',cn.ID.tolist()+infos['rLAV_nLAV'].ID[keep].tolist())
            summary[region]={'branch':branch,'retained_rLAV':len(retained),'parent_LAV':len(selected),
                             'nLAV':0 if nb is None else sum(1 for _ in open(str(nb)+'.bim')),'GRMs':grms}
            dump(out/'summary.json',summary)
    dump(out/'COMPLETE.json',{'completed':True,'regions':list(summary),'grm_count':sum(len(x['GRMs']) for x in summary.values()),'finished':time.strftime('%F %T')})
    print('COMPLETE',json.dumps(summary),flush=True)

if __name__=='__main__': main()
