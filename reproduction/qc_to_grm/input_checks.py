"""Read-only preflight for the 731-person manuscript workflow."""
import gzip
from pathlib import Path

import pysam


AUTOSOMES = [str(i) for i in range(1, 23)]
INDEX = {"STR": ".tbi", "nonSTR": ".csi"}


def sample_order(table):
    rows = [line.split() for line in table.read_text().splitlines() if line.strip()]
    if any(len(row) != 2 or row[0] != row[1] for row in rows):
        raise ValueError("Expected two identical ID columns in keep_samples_plink.txt")
    ids = [row[1] for row in rows]
    if len(ids) != 731 or len(set(ids)) != 731:
        raise ValueError("Expected 731 distinct study samples")
    return ids


def check_reference(ref, fai, annotation):
    with pysam.FastaFile(str(ref), filepath_index=str(fai)) as fasta:
        for chrom in AUTOSOMES:
            if chrom not in fasta.references or len(fasta.fetch(chrom, 0, 1)) != 1:
                raise ValueError("Expected FASTA and FAI with numeric contigs 1-22")
    opener = gzip.open if annotation.suffix == ".gz" else open
    with opener(annotation, "rt") as f:
        if not f.readline().startswith("##fileformat=VCF"):
            raise ValueError("Expected TRCompDB in VCF format")
        header = next((line for line in f if not line.startswith("##")), "")
        if header.split()[:8] != "#CHROM POS ID REF ALT QUAL FILTER INFO".split():
            raise ValueError("Malformed TRCompDB column header")
        fields = f.readline().rstrip("\r\n").split("\t", 8)
        if len(fields) < 8 or not fields[1].isdigit() or not any(
                x.startswith("RU=") and len(x) > 3 for x in fields[7].split(";")):
            raise ValueError("Expected a TRCompDB record with an RU motif")


def check_vcf(vcf, index, samples):
    with pysam.VariantFile(str(vcf), index_filename=str(index)) as vf:
        if list(vf.header.samples) != samples:
            raise ValueError("VCF sample IDs or column order differ from the sample list: " + vcf.name)
        if "GT" not in vf.header.formats:
            raise ValueError("Missing FORMAT/GT in " + vcf.name)
        for chrom in AUTOSOMES:
            record = next(vf.fetch(chrom), None)
            if record is None or record.contig != chrom or "GT" not in record.format:
                raise ValueError("Could not retrieve a GT record on chromosome " + chrom)
    # Read sequentially as well. Indexed probes alone cannot detect malformed interior rows.
    with pysam.VariantFile(str(vcf), index_filename=str(index)) as vf:
        last = (0, 0)
        rows = 0
        for record in vf:
            if record.contig not in AUTOSOMES or record.pos < 1 or "GT" not in record.format:
                raise ValueError("Unexpected contig, position or FORMAT in " + vcf.name)
            key = (int(record.contig), record.pos)
            if key < last:
                raise ValueError("Expected VCF sorted by chromosome and position: " + vcf.name)
            last = key
            rows += 1
    return rows


def validate_inputs(cfg, base, verify_sha256, digest):
    def path(name):
        return (base / name).resolve()

    ref = path(cfg["reference"])
    fai = Path(str(ref) + ".fai")
    annotation = path(cfg["tr_annotation"])
    sample_file = path(cfg["samples"])
    files = [ref, fai, annotation, sample_file]
    branches = cfg["branches"]
    if len(branches) != 2 or {b["name"] for b in branches} != set(INDEX):
        raise ValueError("Expected exactly the STR and nonSTR study branches")
    pairs = []
    for branch in branches:
        vcf = path(branch["vcf"])
        index = Path(str(vcf) + INDEX[branch["name"]])
        adjacent = [p for p in (Path(str(vcf) + ".tbi"), Path(str(vcf) + ".csi")) if p.exists()]
        if adjacent != [index]:
            raise ValueError("Expected only the matching index beside " + vcf.name + ": " + index.name)
        files.extend([vcf, index])
        pairs.append((vcf, index))
    if len({p.resolve() for p in files}) != len(files):
        raise ValueError("Expected eight distinct input files")
    for f in files:
        if not f.is_file() or not f.stat().st_size:
            raise ValueError("Missing or empty input: " + str(f))

    # Never substitute newly computed hashes for the expected historical values.
    if verify_sha256:
        items = cfg.get("input_lock", [])
        expected = {path(item["path"]): item["sha256"] for item in items}
        if len(items) != len(files) or set(expected) != {p.resolve() for p in files}:
            raise ValueError("Input lock must cover all eight study files exactly once")
    inputs = []
    for f in files:
        actual = digest(f) if verify_sha256 else None
        if verify_sha256 and actual != expected[f.resolve()]:
            raise RuntimeError("Input hash mismatch: " + str(f))
        inputs.append(dict(path=str(f), bytes=f.stat().st_size, sha256=actual))
    samples = sample_order(sample_file)
    check_reference(ref, fai, annotation)
    for vcf, index in pairs:
        rows = check_vcf(vcf, index, samples)
        next(item for item in inputs if item["path"] == str(vcf))["records"] = rows
    return inputs, samples
