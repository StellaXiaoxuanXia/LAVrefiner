#!/usr/bin/env python3
"""Run the study refinement implementation for STR or non-STR input."""
import argparse,sys,os,json,pathlib,hashlib,importlib,multiprocessing

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--profile',required=True,choices=['str_stage','non_str_stage'])
    ap.add_argument('--vcf',required=True,help='BGZF VCF with .tbi or .csi; keep original sample/record order')
    ap.add_argument('--ref',required=True,help='Original CHM13 FASTA with existing .fai')
    ap.add_argument('--tr-vcf',required=True,help='Assembly-matched TRCompDB original annotation VCF')
    ap.add_argument('--out',required=True,help='A new, nonexistent output directory')
    ap.add_argument('--threads',type=int,default=4)
    args=ap.parse_args()
    if not sys.platform.startswith('linux'):ap.error('Linux is required because the TR workers use fork.')
    if args.threads<1:ap.error('--threads must be positive')
    vcf=pathlib.Path(args.vcf).resolve();ref=pathlib.Path(args.ref).resolve();tr=pathlib.Path(args.tr_vcf).resolve();out=pathlib.Path(args.out).resolve()
    for p in [vcf,ref,tr]:
        if not p.is_file():ap.error('Missing input: '+str(p))
    if not any(pathlib.Path(str(vcf)+s).is_file() for s in ['.tbi','.csi']):ap.error('Input VCF needs an existing .tbi or .csi index')
    if not pathlib.Path(str(ref)+'.fai').is_file():ap.error('Reference needs an existing .fai; original input will not be indexed automatically')
    if out.exists():ap.error('Refusing to reuse an existing output directory')
    root=pathlib.Path(__file__).resolve().parent
    package='SVrefiner' if args.profile=='str_stage' else 'LAVrefiner'
    source=root/'vendor'/args.profile/package
    files={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source.rglob('*.py')}
    manifest=json.loads((root/'code_sha256.json').read_text())
    if any(manifest.get(p)!=h for p,h in files.items()):ap.error('Source hashes differ from delivered snapshot')
    out.mkdir(parents=True);(out/'inputs').mkdir()
    # This symlink is READ-ONLY input use. The historical code creates its index next to the
    # symlink inside this new output directory, never beside the original annotation file.
    local_tr=out/'inputs'/tr.name;local_tr.symlink_to(tr)
    invocation={'profile':args.profile,'source':str(source),'source_sha256':files,'inputs':{'vcf':str(vcf),'ref':str(ref),'tr_vcf':str(tr)},'threads':args.threads,'write_matrix':'NO','python':sys.version,'historical_source_kind':'Reconstructed v0.3.0 study refinement with prealignment results collected in submission order'}
    (out/'invocation.json').write_text(json.dumps(invocation,indent=2))
    sys.dont_write_bytecode=True
    multiprocessing.set_start_method('fork',force=True)
    sys.path.insert(0,str(source.parent))
    # Load the selected implementation before any installed package.
    cli=importlib.import_module(package+'.cli')
    assert pathlib.Path(cli.__file__).resolve().is_relative_to(source) if hasattr(pathlib.Path(),'is_relative_to') else str(pathlib.Path(cli.__file__).resolve()).startswith(str(source)+os.sep)
    command=['run-all','--vcf',str(vcf),'--ref',str(ref),'--tr-vcf',str(local_tr),'--out',str(out/'result'),'--threads',str(args.threads),'--write-matrix','NO']
    sys.argv=[str(pathlib.Path(__file__).resolve())]+command
    print('Historical source:',cli.__file__,flush=True)
    print('Study refinement v0.3.0',flush=True)
    cli.cli.main(args=command,standalone_mode=False)
    output=out/'result'/('rSV.vcf' if package=='SVrefiner' else 'rLAV.vcf')
    if not output.is_file():raise RuntimeError('Expected output VCF not created')
    print('Completed:',output,flush=True)

if __name__=='__main__':main()
