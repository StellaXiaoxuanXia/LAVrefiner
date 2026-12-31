"""Optional complete-row parsing for large, local BGZF VCFs.

No position index queries: ranges partition physical lines, even for ties.
The caller retains the original handle at the first record for serial fallback.
"""
import json
import os
import struct
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from typing import NamedTuple

if __name__ == "__main__":
    # Use the same pysam installation as the caller in the isolated interpreter.
    sys.path.insert(0, sys.argv[1])
import pysam


MIN_SAMPLES = 16384
MIN_BYTES = 8 << 20
MAX_READERS = 8
MAX_METADATA = 16 << 20  # approximate bytes per reader, never include sample data


class _Site(NamedTuple):
    chrom: str
    pos: int
    ref: str
    alts: tuple
    format: tuple
    end_info: str
    stop: int


def _cuts(path, first, size, workers):
    """Walk the BGZF size chain, never search payload bytes for gzip magic."""
    block = first >> 16
    cuts = [first]
    with open(path, "rb", buffering=1 << 20) as src:
        for i in range(1, workers):
            target = (first >> 16) + (size - (first >> 16)) * i // workers
            while block < target:
                src.seek(block)
                header = src.read(18)
                if (header[:4] != b"\x1f\x8b\x08\x04" or
                        header[10:16] != b"\x06\x00BC\x02\x00"):
                    raise ValueError("Noncanonical BGZF block")
                length = struct.unpack_from("<H", header, 16)[0] + 1
                if length < 28 or block + length > size:
                    raise ValueError("Invalid BGZF block length")
                block += length
            if cuts[-1] < block << 16 and block < size - 28:
                cuts.append(block << 16)
    return cuts


def _after_line(raw, offset):
    # Even when a block begins on a line boundary, assign that line to the
    # preceding part. Adjacent readers make the exact same choice.
    raw.seek(offset)
    if raw.tell() != offset:
        raise ValueError("Cannot seek BGZF block")
    raw.readline()
    end = raw.tell()
    if end <= offset:
        raise ValueError("Missing BGZF boundary")
    return end


def _parse(path, start, stop):
    rows = []
    budget = MAX_METADATA
    with pysam.VariantFile(path) as src, pysam.BGZFile(path, "rb") as raw:
        if start != src.tell():
            start = _after_line(raw, start)
        if stop is not None:
            stop = _after_line(raw, stop)
        if src.seek(start) != 0 or src.tell() != start:
            raise ValueError("Cannot seek VCF record")
        offset = start
        while stop is None or offset < stop:
            record = next(src, None)  # Full HTSlib parse, including every FORMAT column.
            if record is None:
                break
            alts = record.alts
            if not alts or alts[0].startswith("<"):
                raise ValueError("Use serial symbolic-allele handling")
            budget -= 128 + len(record.chrom) + len(record.ref) + sum(map(len, alts))
            if budget < 0:
                raise ValueError("Large metadata batch")
            info = str(record).split("\t", 8)[7] if "END" in record.header.info else ""
            if "END=" not in info:
                info = ""
            budget -= len(info)
            rows.append((offset, record.chrom, record.pos, record.ref, alts,
                         tuple(record.format), info, record.stop))
            new_offset = src.tell()
            if new_offset <= offset:
                raise ValueError("Non-increasing VCF offsets")
            offset = new_offset
        if stop is not None and offset != stop:
            raise ValueError("Incomplete VCF partition")
    return rows


def _read_part(path, start, stop):
    # A private stderr catches HTSlib diagnostics without changing global
    # verbosity or the parent's header. Replay the serial reader on any issue.
    library = os.path.dirname(os.path.dirname(os.path.abspath(pysam.__file__)))
    cmd = [sys.executable, "-I", "-B", os.path.abspath(__file__), library, path,
           str(start), str(stop) if stop is not None else ""]
    proc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True)
    if proc.returncode or proc.stderr:
        raise ValueError("Recheck input serially")
    return [(offset, _Site(chrom, pos, ref, tuple(alts), *extra))
            for offset, chrom, pos, ref, alts, *extra in json.loads(proc.stdout)]


def parallel_records(path, vcf, threads):
    """Return ordered (source offset, site) entries or None for original parsing."""
    if threads < 2:
        return None
    try:
        path = os.fsdecode(path)
        if (vcf.format != "VCF" or vcf.compression != "BGZF" or
                len(vcf.header.samples) < MIN_SAMPLES or not os.path.isfile(path) or
                not any(os.path.isfile(path + ext) for ext in (".tbi", ".csi"))):
            return None
        before = os.stat(path)
        first = vcf.tell()
        if before.st_size - (first >> 16) < MIN_BYTES:
            return None
        cuts = _cuts(path, first, before.st_size, min(threads, MAX_READERS))
        if len(cuts) < 2:
            return None
        rows = []
        with ThreadPoolExecutor(max_workers=len(cuts)) as pool:
            jobs = [pool.submit(_read_part, path, a, b)
                    for a, b in zip(cuts, cuts[1:] + [None])]
            for job in jobs:  # physical order, regardless of completion order
                part = job.result()
                if part and rows and part[0][0] <= rows[-1][0]:
                    return None
                rows.extend(part)
        after = os.stat(path)
        if (not os.path.samestat(before, after) or before.st_size != after.st_size or
                before.st_mtime_ns != after.st_mtime_ns or not rows or rows[0][0] != first):
            return None
        return rows
    except (OSError, RuntimeError, ValueError, TypeError, struct.error, subprocess.SubprocessError):
        return None


if __name__ == "__main__":
    try:
        result = _parse(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]) if sys.argv[4] else None)
        json.dump(result, sys.stdout, separators=(",", ":"))
    except Exception:
        # Report all diagnostics through the original reader in input order.
        sys.exit(1)
