#!/usr/bin/env python3
"""Read-only, aggregate-only replay audit for sorted autosomal VCFs (Python >=3.8)."""
import argparse
from collections import Counter, defaultdict
import gzip
import itertools
import json
import os
from pathlib import Path
import re
import struct
import sys
import time

COLUMNS = b'#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT'.split()
GT = re.compile(rb'(?:\d+|\.)(?:[/|](?:\d+|\.))*')
SPLIT = re.compile(rb'[/|]')
EOF_BLOCK = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
AUTOSOMES = {prefix + str(i).encode(): i for prefix in (b'', b'chr') for i in range(1, 23)}
FIELDS = ('archive_rows new_rows paired_rows archive_only_rows new_only_rows '
          'key_rows_moved row_bytes_different same_position_order_changes '
          'archive_duplicate_excess new_duplicate_excess duplicate_sensitive_pairs '
          'qual_diff filter_diff info_diff format_diff other_sample_cells_diff '
          'gt_compared gt_different gt_different_rows gt_ploidy_diff '
          'gt_missing_pattern_diff gt_phase_diff gt_order_only gt_alleles_diff '
          'gt_phase_only gt_missing_alleles_archive gt_missing_alleles_new '
          'gt_unpaired_archive gt_unpaired_new').split()


class Invalid(Exception):
    pass


def check(ok, message):
    if not ok:
        raise Invalid(message)


def equal_bytes(a, b):
    with open(a, 'rb') as x, open(b, 'rb') as y:
        while True:
            p = x.read(1024 * 1024)
            if p != y.read(1024 * 1024):
                return False
            if not p:
                return True


def index_check(path, ext, counts):
    """Check BGZF EOF, gzip CRC, index structure, contig order and mapped counts.
    Indexed retrieval still needs an independent tabix or BCFtools check.
    """
    with open(path, 'rb') as f:
        f.seek(-len(EOF_BLOCK), 2)
        check(f.read() == EOF_BLOCK, 'VCF BGZF terminal block missing')
    with gzip.open(str(path) + ext, 'rb') as stream:
        data = memoryview(stream.read())
    cursor = 0

    def take(n):
        nonlocal cursor
        check(n >= 0 and cursor + n <= len(data), 'index short read')
        cursor += n
        return data[cursor-n:cursor]

    def unpack(fmt):
        return struct.unpack('<' + fmt, take(struct.calcsize('<' + fmt)))

    csi = ext == '.csi'
    check(bytes(take(4)) == (b'CSI\x01' if csi else b'TBI\x01'), 'wrong index type')
    if csi:
        shift, depth, length = unpack('iii')
        check(0 <= depth <= 12 and length >= 28, 'invalid CSI depth or auxiliary header')
        aux = take(length)
        nref, = unpack('i')
    else:
        depth = 5
        nref, = unpack('i')
        aux = take(28)
    conf = struct.unpack('<7i', aux[:28])
    check(conf[0] == 2 and conf[-1] > 0, 'expected tabix VCF index')
    names = bytes(aux[28:28+conf[-1]] if csi else take(conf[-1])).rstrip(b'\0').split(b'\0')
    check(nref == len(names) and names == list(counts), 'index contigs differ from VCF')
    pseudo = ((1 << (3 * (depth + 1))) - 1) // 7 + 1
    metadata = 0
    for chrom in names:
        nbin, = unpack('i')
        check(nbin > 0, 'index has empty contig')
        for _ in range(nbin):
            number, = unpack('I')
            if csi:
                take(8)
            n, = unpack('i')
            v = take(16*n)
            if number == pseudo:
                check(n == 2, 'invalid index count bin')
                mapped, unmapped = struct.unpack('<QQ', v[16:])
                check(mapped == counts[chrom] and not unmapped, 'index record count differs from stream')
                metadata += 1
        if not csi:
            n, = unpack('i')
            take(8*n)
    check(len(data)-cursor in (0, 8), 'unexpected trailing index data')
    return {'contigs': nref, 'contigs_with_verified_counts': metadata, 'passed': True}


def read_header(f):
    lines = []
    for line in f:
        if line.startswith(b'##'):
            lines.append(line)
            continue
        a = line.rstrip(b'\r\n').split(b'\t')
        check(a[:9] == COLUMNS and len(a) > 9, 'missing or invalid #CHROM header')
        ids = a[9:]
        check(len(set(ids)) == len(ids) and all(ids), 'duplicate or missing sample ID')
        return lines, line, ids
    raise Invalid('empty or truncated VCF header')


def decode(fields, n):
    fmt = fields[8].split(b':')
    check(len(set(fmt)) == len(fmt) and b'GT' in fmt, 'invalid FORMAT or absent GT')
    j = fmt.index(b'GT')
    samples = fields[9].split(b'\t')
    check(len(samples) == n, 'incorrect sample count in row')
    calls = []
    for sample in samples:
        values = sample.split(b':')
        check(j < len(values) <= len(fmt) and GT.fullmatch(values[j]), 'invalid or missing GT token')
        calls.append((values.pop(j), values))
    return calls


def records(f, n, region, counts):
    """Stream all contigs to EOF even when only one is compared."""
    tabs = b'\t' * (n-1)
    previous = None
    last = 0
    ordinal = 0
    for raw in f:
        named = raw.split(b'\t',1)[0]
        check(named in AUTOSOMES, 'unexpected chromosome')
        chrom = AUTOSOMES[named]
        if previous != named:
            check(named not in counts, 'discontiguous chromosome')
            previous, last = named, 0
        counts[named] += 1
        if region and chrom != region:
            continue
        parts = raw.rstrip(b'\r\n').split(b'\t', 9)
        check(len(parts) == 10 and parts[1].isdigit(), 'malformed VCF record')
        pos = int(parts[1])
        check(pos > 0 and pos >= last, 'invalid or decreasing POS')
        last = pos
        calls = parts[9]
        # Common biallelic GT-only form. Validate all columns in C-level byte operations.
        ok = (parts[8] == b'GT' and len(calls) == 4*n-1 and calls[3::4] == tabs and
              not calls[1::4].translate(None,b'|/') and not calls[::2].translate(None,b'01.'))
        parsed = None if ok else decode(parts, n)
        ordinal += 1
        yield (chrom, pos), tuple(parts[:5]), parts, ordinal, raw, parsed


def grouped(rows):
    for coord, stream in itertools.groupby(rows, key=lambda r: r[0]):
        yield coord, list(stream)


def flag_genotypes(gt1, gt2, tally):
    a, b = SPLIT.split(gt1), SPLIT.split(gt2)
    if len(a) != len(b):
        tally['gt_ploidy_diff'] += 1
    if (b'.' in a or b'.' in b) and [c==b'.' for c in a] != [c==b'.' for c in b]:
        tally['gt_missing_pattern_diff'] += 1
    sep1, sep2 = SPLIT.findall(gt1), SPLIT.findall(gt2)
    if sep1 != sep2:
        tally['gt_phase_diff'] += 1
    if a == b:
        tally['gt_phase_only'] += 1
    elif sorted(a) == sorted(b) and sep1 == sep2:
        tally['gt_order_only'] += 1
    if sorted(a) != sorted(b):
        tally['gt_alleles_diff'] += 1


def pair(x, y, idx, same_samples, na, nb, tally):
    _, _, a, ax, raw1, parsed1 = x
    _, _, b, bx, raw2, parsed2 = y
    tally['paired_rows'] += 1
    tally['gt_compared'] += len(idx)
    if ax != bx:
        tally['key_rows_moved'] += 1
    if raw1 != raw2:
        tally['row_bytes_different'] += 1
        for i, label in enumerate(('qual_diff','filter_diff','info_diff','format_diff'), 5):
            if a[i] != b[i]:
                tally[label] += 1
    if same_samples and a[8] == b[8] == b'GT' and a[9] == b[9]:
        missing = a[9].count(b'.')
        tally['gt_missing_alleles_archive'] += missing
        tally['gt_missing_alleles_new'] += missing
        return
    g1 = parsed1 or decode(a, na)
    g2 = parsed2 or decode(b, nb)
    diff = 0
    for i, j in idx:
        gt1, rest1 = g1[i]
        gt2, rest2 = g2[j]
        tally['gt_missing_alleles_archive'] += gt1.count(b'.')
        tally['gt_missing_alleles_new'] += gt2.count(b'.')
        if rest1 != rest2:
            tally['other_sample_cells_diff'] += 1
        if gt1 != gt2:
            diff += 1
            flag_genotypes(gt1, gt2, tally)
    if diff:
        tally['gt_different'] += diff
        tally['gt_different_rows'] += 1


def scan(left, right, sample1, sample2):
    same = sample1 == sample2
    rev = {name:i for i,name in enumerate(sample2)}
    idx = [(i, rev[name]) for i,name in enumerate(sample1) if name in rev]
    per = defaultdict(Counter)
    a, b = next(left,None), next(right,None)
    while a or b:
        key = min(a[0], b[0]) if a and b else (a or b)[0]
        x, y = [], []
        if a and a[0] == key:
            x, a = a[1], next(left,None)
        if b and b[0] == key:
            y, b = b[1], next(right,None)
        tally = per[str(key[0])]
        tally['archive_rows'] += len(x)
        tally['new_rows'] += len(y)
        if len(x) == len(y) == 1 and x[0][1] == y[0][1]:
            pair(x[0], y[0], idx, same, len(sample1), len(sample2), tally)
            continue
        # Match only the exact five-field key, then occurrence within that key.
        # Recovery of these pairs is diagnostic and cannot restore a strict pass.
        xx, yy = defaultdict(list), defaultdict(list)
        for item in x: xx[item[1]].append(item)
        for item in y: yy[item[1]].append(item)
        if xx.keys() == yy.keys() and [i[1] for i in x] != [i[1] for i in y] and all(
                len(xx[k]) == len(yy[k]) for k in xx):
            tally['same_position_order_changes'] += 1
        tally['archive_duplicate_excess'] += len(x)-len(xx)
        tally['new_duplicate_excess'] += len(y)-len(yy)
        for k in xx.keys() | yy.keys():
            nl,nr = len(xx[k]),len(yy[k])
            tally['archive_only_rows'] += max(nl-nr,0)
            tally['new_only_rows'] += max(nr-nl,0)
            if max(nl,nr) > 1:
                tally['duplicate_sensitive_pairs'] += min(nl,nr)
            for r1, r2 in zip(xx[k], yy[k]):
                pair(r1,r2,idx,same,len(sample1),len(sample2),tally)
    total = Counter()
    for counts in per.values():
        counts['gt_unpaired_archive'] = counts['archive_rows']*len(sample1)-counts['gt_compared']
        counts['gt_unpaired_new'] = counts['new_rows']*len(sample2)-counts['gt_compared']
        check(counts['archive_rows']==counts['paired_rows']+counts['archive_only_rows'] and
              counts['new_rows']==counts['paired_rows']+counts['new_only_rows'], 'internal pair count inconsistency')
        total.update(counts)
    return ({k:total[k] for k in FIELDS}, {k:{f:c[f] for f in FIELDS} for k,c in per.items()})


def compare(archive, candidate, samples, expected, ext, region):
    counts1, counts2 = Counter(), Counter()
    with gzip.open(archive,'rb') as a, gzip.open(candidate,'rb') as b:
        m1, col1, s1 = read_header(a)
        m2, col2, s2 = read_header(b)
        t, bychr = scan(grouped(records(a,len(s1),region,counts1)),
                        grouped(records(b,len(s2),region,counts2)),s1,s2)
    check(t['archive_rows'] > 0, 'empty archive or requested chromosome absent')
    check(t['new_rows'] > 0, 'empty candidate or requested chromosome absent')
    idx1 = index_check(archive,ext,counts1) if ext else None
    idx2 = index_check(candidate,ext,counts2) if ext else None
    index_equal = equal_bytes(str(archive)+ext,str(candidate)+ext) if ext else None
    compressed = equal_bytes(archive,candidate)
    header = m1 == m2 and col1 == col2
    order = not any(t[k] for k in ('archive_only_rows','new_only_rows','key_rows_moved'))
    body = order and not t['row_bytes_different']
    size_ok = ((expected is None or t['new_rows'] == t['archive_rows'] == expected) and
               len(s1) == len(s2) == samples)
    data = size_ok and body and col1 == col2
    cat = lambda h,p: [line for line in h if line.startswith(p)]
    whole = not region or (sum(counts1.values()) == t['archive_rows'] and
                           sum(counts2.values()) == t['new_rows'])
    return dict(completed=True, region=region, expected_samples=samples, expected_rows=expected,
                archive_samples=len(s1),new_samples=len(s2),sample_set_equal=set(s1)==set(s2),
                sample_order_equal=s1==s2, samples_only_archive=len(set(s1)-set(s2)),
                samples_only_new=len(set(s2)-set(s1)),expected_counts_ok=size_ok,
                meta_header_equal=m1==m2, column_header_equal=col1==col2, header_equal=header,
                contig_header_equal=cat(m1,b'##contig=')==cat(m2,b'##contig='),
                date_header_equal=cat(m1,b'##fileDate=')==cat(m2,b'##fileDate='),
                program_header_equal=cat(m1,(b'##source=',b'##bcftools'))==cat(m2,(b'##source=',b'##bcftools')),
                header_only_lines_archive=sum((Counter(m1)-Counter(m2)).values()),
                header_only_lines_new=sum((Counter(m2)-Counter(m1)).values()),
                site_order_equal=order,body_equal=body,gt_equal=(size_ok and s1==s2 and order and
                t['gt_compared']==samples*t['archive_rows'] and not t['gt_different']),
                data_equal=data,uncompressed_equal=header and body if whole else compressed or None,
                compressed_equal=compressed,index_equal=index_equal,index_ext=ext,
                whole_files_compared_for_rows=whole,archive_index=idx1,new_index=idx2,
                files_equal=bool(compressed and index_equal),totals=t,by_chromosome=bychr,
                diagnostic_pairing='five fields and duplicate rank, matched samples only; GT categories may overlap')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('candidate',type=Path)
    p.add_argument('report',type=Path)
    p.add_argument('--samples',type=int,default=731)
    p.add_argument('--rows',type=int)
    p.add_argument('--index',choices=['.tbi','.csi'])
    p.add_argument('--region')
    a = p.parse_args()
    try:
        check(not a.report.exists() and not a.report.is_symlink(),'report already exists')
        region = AUTOSOMES.get(a.region.encode()) if a.region else None
        check(not a.region or region is not None,'invalid requested autosome')
        start=time.monotonic()
        result=compare(a.archive,a.candidate,a.samples,a.rows,a.index,region)
        result['wall_seconds']=round(time.monotonic()-start,3)
        with a.report.open('x') as out:
            json.dump(result,out,indent=2,sort_keys=True)
            out.write('\n')
        print(json.dumps({k:result[k] for k in ('completed','data_equal','gt_equal','files_equal','totals')}))
    except Exception as e:
        print('INCOMPLETE:',str(e) if isinstance(e,Invalid) else type(e).__name__,file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
