#!/usr/bin/env python3
"""Rebuild the two study VCFs from unphased PanGenie calls and MAGE metadata."""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

CODE = Path(__file__).resolve().parent
REPRODUCTION = CODE.parent
TARGETS = (("InDel_QCed", ".tbi"), ("LAV_STR_masked", ".csi"))


def stamp():
    return datetime.now(timezone.utc).isoformat()


def sample_lists(table, out):
    with table.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        if (rows.fieldnames or []).count("sample_kgpID") != 1:
            raise ValueError("Expected one sample_kgpID column in the MAGE sample table")
        ids = [r["sample_kgpID"] for r in rows]
    if (len(ids) != 731 or len(set(ids)) != 731 or
            any(not s or any(c.isspace() for c in s) for s in ids)):
        raise ValueError("Expected 731 distinct MAGE sample IDs without whitespace")
    ids.sort()
    for filename, columns in (("keep_samples.txt", 1), ("keep_samples_plink.txt", 2)):
        with (out / filename).open("x", encoding="utf-8", newline="") as f:
            f.writelines("\t".join([s] * columns) + "\n" for s in ids)
    return ids


def unpack_masks(out):
    manifest = {}
    for line in (REPRODUCTION / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split(None, 1)
        manifest[name] = digest
    for name in ("CHM13_masker.bed", "STR_CHM13_mask_noprefix.bed"):
        mask = REPRODUCTION / "masks" / (name + ".gz")
        rel = mask.relative_to(REPRODUCTION.parent).as_posix()
        if hashlib.sha256(mask.read_bytes()).hexdigest() != manifest[rel]:
            raise ValueError("Packaged mask differs from manifest: " + name)
        with gzip.open(mask, "rb") as src, (out / name).open("xb") as dest:
            shutil.copyfileobj(src, dest)


def expected_counts(mode):
    with (REPRODUCTION / "validation/upstream_counts.tsv").open() as f:
        return {r["stage"]: int(r[mode]) for r in csv.DictReader(f, delimiter="\t")
                if r[mode] != "-"}


def audit_counts(out, expected):
    with (out / "counts.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    observed = {r["stage"]: int(r["observed"]) for r in rows}
    if len(observed) != len(rows):
        raise ValueError("Duplicate stage in counts.tsv")
    return sorted(k for k in set(expected) | set(observed) if expected.get(k) != observed.get(k))


def compare_archive(mode, out, archive, expected):
    # Only the optional audit reads historical outputs. The build never uses them.
    results = {}
    for name, ext in TARGETS:
        vcf = name + ".vcf.gz"
        report = out / (name + ".json")
        cmd = [sys.executable, "-B", str(CODE / "compare_vcf.py"),
               str(archive / vcf), str(out / "05_rSV" / vcf), str(report),
               "--samples", "731", "--rows", str(expected[name]), "--index", ext]
        if mode == "pilot":
            cmd.extend(["--region", "1"])
        subprocess.run(cmd, check=True)
        info = json.loads(report.read_text())
        results[name] = all(info[k] for k in ("completed", "data_equal", "gt_equal"))
    return results


def run(args):
    vcf = args.vcf.absolute()
    out = args.out.absolute()
    required = [vcf, Path(str(vcf) + ".tbi"), args.mage]
    if args.archive:
        for name, ext in TARGETS:
            required.extend(args.archive / (name + ".vcf.gz" + suffix) for suffix in ("", ext))
    for f in required:
        if not f.is_file() or not f.stat().st_size:
            raise ValueError("Missing or empty input: " + str(f))
    for tool in ("bash", "awk", "gzip", "cmp", "bcftools", "bgzip", "bedtools", "plink"):
        if not shutil.which(tool):
            raise ValueError("Missing tool on PATH: " + tool)
    if "setGT" not in subprocess.check_output(["bcftools", "plugin", "-l"], text=True).splitlines():
        raise ValueError("BCFtools could not find the setGT plugin")
    expected = expected_counts(args.mode)
    out.mkdir(parents=True, exist_ok=False)
    logs = out / "logs"
    logs.mkdir()
    print("Preparing", args.mode, "in", out, flush=True)
    ids = sample_lists(args.mage, out)
    with (logs / "preflight.log").open("x") as log:
        version = {"python": sys.version.split()[0]}
        for tool in ("bcftools", "bgzip", "bedtools", "plink", "bash"):
            text = subprocess.check_output([tool, "--version"], stderr=subprocess.STDOUT, text=True)
            version[tool] = text.splitlines()[0]
        samples = subprocess.check_output(["bcftools", "query", "-l", str(vcf)],
                                          stderr=log, text=True).splitlines()
        if len(samples) != 3207 or len(set(samples)) != 3207 or not set(ids).issubset(samples):
            raise ValueError("Expected 3,207 unique PanGenie columns including all 731 MAGE IDs")
        unpack_masks(out)
        # A private TBI avoids modifying the public release or using an unrelated sidecar.
        raw = out / "source.vcf.gz"
        raw.symlink_to(vcf)
        subprocess.run(["bcftools", "index", "-t", "-o", str(raw) + ".tbi", str(vcf)],
                       check=True, stderr=log)
        def index_stats(path):
            return subprocess.check_output(["bcftools", "index", "-s", str(path)], stderr=log)
        if index_stats(vcf) != index_stats(raw):
            raise ValueError("Source index statistics differ from the rebuilt index")
    info = dict(mode=args.mode, started=args.started, tools=version, input_columns=len(samples),
                source=str(vcf), mage=str(args.mage.absolute()), study_samples=len(ids))
    (out / "inputs.json").write_text(json.dumps(info, indent=2) + "\n")
    env = dict(os.environ, CODE=str(CODE), SRC=str(raw), MODE=args.mode, QC_PYTHON=sys.executable)
    print("Building VCFs. Follow progress.tsv in the output directory.", flush=True)
    subprocess.run(["bash", str(CODE / "build_vcfs.sh")], cwd=out, env=env, check=True)
    diff = audit_counts(out, expected)
    matched = compare_archive(args.mode, out, args.archive, expected) if args.archive else None
    summary = dict(mode=args.mode, finished=stamp(), counts_match=not diff, different_stages=diff,
                   archive_records_and_gt_match=matched)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))
    if matched is None:
        print("No archive supplied. Historical records and GT were not compared.")
    return 1 if diff or (matched is not None and not all(matched.values())) else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["pilot", "full"], required=True,
                        help="pilot processes chr1, full builds both study files")
    parser.add_argument("--vcf", type=Path, required=True, help="PanGenie .vcf.gz with adjacent .tbi")
    parser.add_argument("--mage", type=Path, required=True, help="MAGE v1.0 sample metadata TSV")
    parser.add_argument("--out", type=Path, required=True, help="new private directory")
    parser.add_argument("--archive", type=Path, help="optional directory with both historical VCFs and indexes")
    args = parser.parse_args()
    args.started = stamp()
    os.umask(0o077)
    os.environ.update(LC_ALL="C", PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
                      OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    try:
        return run(args)
    except (OSError, ValueError, subprocess.CalledProcessError, EOFError) as exc:
        print("QC incomplete:", exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
