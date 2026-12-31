"""Project diploid, biallelic calls onto one D column at a time."""

from dataclasses import dataclass
from typing import Optional

import numpy as np

MISSING = -999
_UNSET, _UNKNOWN, _IMPLICIT = -3, -2, -1
_GT = ("0/0", "1/0", "1/1", "./.", "0|0", "1|0", "1|1", "0|1")
_GT_FIELDS = np.array([("\t" + gt).encode("ascii") for gt in _GT], dtype="S4")
# Serializing a record is only worthwhile for wide VCFs.
BATCH_MIN = 256


def _decode_unphased(record, dosage, left):
    """Use the validated pysam record, never a second, unsynchronized VCF reader."""
    n = len(dosage)
    if (n < BATCH_MIN or tuple(record.format) != ("GT",)
            or len(record.alts or ()) != 1 or len(record.samples) != n):
        return False
    try:
        # HTSlib renders a complete VCF line in sample order. Only accept
        # canonical GT-only diploids. A missing PS header does not imply "/".
        raw = str(record).split("\t", 9)[-1].encode("ascii")
    except (ValueError, OSError):
        return False
    if len(raw) != 4 * n or not raw.endswith(b"\n"):
        return False
    cells = np.frombuffer(raw, dtype=np.uint8).reshape(n, 4)
    if not (np.all(cells[:-1, 3] == ord("\t")) and np.all(cells[:, 1] == ord("/"))):
        return False
    a, b = cells[:, 0], cells[:, 2]
    missing = (a == ord(".")) & (b == ord("."))
    called = ((a == ord("0")) | (a == ord("1"))) & ((b == ord("0")) | (b == ord("1")))
    if not np.all(called | missing):
        return False
    # Do not touch either destination until the entire row has passed.
    dosage[:] = a.astype(np.int16) + b - 2 * ord("0")
    dosage[missing] = MISSING
    left[:] = a == ord("1")
    return True


def unphased_dosage(d, x):
    """Matrix-only compatibility path. X does not encode phase or PS."""
    source = np.asarray(d, dtype=np.int64).T
    missing = source @ (x < 0) > 0
    return np.where(missing, MISSING, np.minimum(source @ np.maximum(x, 0), 2))


def _ps_id(value):
    if isinstance(value, str) and value.isascii() and value.isdigit() and len(value) <= 10:
        value = int(value)
    return value if isinstance(value, int) and 0 <= value <= 2147483647 else _UNKNOWN


@dataclass
class Projection:
    dosage: np.ndarray
    codes: np.ndarray
    ps: Optional[np.ndarray]
    conflict: np.ndarray
    capped: np.ndarray
    raw: np.ndarray

    def fields(self):
        calls = map(_GT.__getitem__, self.codes.tolist())
        if self.ps is None:
            return ["GT", *calls]
        return ["GT:PS", *(gt + ":" + (str(p) if p >= 0 else ".")
                           for gt, p in zip(calls, self.ps.tolist()))]

    def vcf_fields(self):
        """Same text as joining fields(), without a Python list for wide GT rows."""
        if self.ps is None and len(self.codes) >= BATCH_MIN:
            return "GT" + _GT_FIELDS[self.codes].tobytes().decode("ascii")
        return "\t".join(self.fields())


class Projector:
    def __init__(self, records, n, *, row_count=None):
        self.n = n
        size = len(records) if row_count is None else row_count
        self.x = np.full((size, n), MISSING, dtype=np.int16)
        self.left = np.zeros_like(self.x, dtype=np.uint8)
        # No phase matrix is needed while every row is verified plain GT.
        self._phase = None
        loaded = 0
        for i, rec in enumerate(records):
            if i >= size:
                raise ValueError("Unexpected number of genotype rows")
            loaded += 1
            if _decode_unphased(rec, self.x[i], self.left[i]):
                continue
            phases = self.phase[i]
            has_ps = "PS" in rec.format
            for j, call in enumerate(rec.samples.values()):
                gt = call.get("GT")
                if not gt or len(gt) != 2 or gt[0] not in (0, 1) or gt[1] not in (0, 1):
                    continue
                self.x[i, j] = gt[0] + gt[1]
                self.left[i, j] = gt[0]
                if call.phased:
                    phases[j] = _ps_id(call.get("PS")) if has_ps else _IMPLICIT
        if loaded != size:
            raise ValueError("Unexpected number of genotype rows")

    @property
    def phase(self):
        """Materialize unknown phases for mixed groups or explicit array access."""
        if self._phase is None:
            self._phase = np.full_like(self.x, _UNKNOWN, dtype=np.int32)
        return self._phase

    @phase.setter
    def phase(self, values):
        self._phase = values

    def _confirmed_collision(self, indices, j):
        # Only needed for >2 copies. A comparable pair can still conflict
        # when a third ALT has an unrelated or unknown phase set.
        seen = {}
        for i in indices:
            ps = self.phase[i, j]
            if ps < _IMPLICIT or self.x[i, j] == 0:
                continue
            sides = int(self.left[i, j]) | (int(self.x[i, j] - self.left[i, j]) << 1)
            occupied = seen.get(ps, 0)
            if occupied & sides:
                return True
            seen[ps] = occupied | sides
        return False

    def column(self, indices, chunk=4096):
        if not len(indices) or chunk < 1:
            raise ValueError("Expected contributing D rows and a positive chunk size")
        # One row of scratch space per field. No pairwise sample table.
        missing = np.zeros(self.n, dtype=bool)
        raw = np.zeros(self.n, dtype=np.int64)
        left = np.zeros_like(raw)
        phase = np.full(self.n, _UNSET, dtype=np.int32)
        for begin in range(0, self.n, chunk):
            sl = slice(begin, begin + chunk)
            counts = self.x[indices, sl]
            missing[sl] = (counts < 0).any(axis=0)
            raw[sl] = np.maximum(counts, 0).sum(axis=0, dtype=np.int64)
            if self._phase is None:
                continue
            left[sl] = self.left[indices, sl].sum(axis=0, dtype=np.int64)
            block = phase[sl]
            for i in indices:
                # Reference-only calls do not alter ALT orientation.
                active = (self.x[i, sl] > 0) | (raw[sl] == 0)
                incoming = self.phase[i, sl]
                first = active & (block == _UNSET)
                block[first] = incoming[first]
                block[active & (block != incoming)] = _UNKNOWN

        conflict = ~missing & (raw == 2) & (phase >= _IMPLICIT) & (left != 1)
        overflow = ~missing & (raw > 2)
        if self._phase is not None:
            for j in np.flatnonzero(overflow):
                conflict[j] = self._confirmed_collision(indices, j)
        capped = overflow & ~conflict
        phase[missing | conflict | capped] = _UNKNOWN
        explicit = bool((phase >= 0).any())
        if explicit:
            # FORMAT applies to all samples. Never invent a PS ID.
            phase[phase == _IMPLICIT] = _UNKNOWN
        phased = phase >= _IMPLICIT
        dosage = np.where(missing | conflict, MISSING, np.minimum(raw, 2))
        codes = np.where(dosage == MISSING, 3, dosage).astype(np.uint8)
        codes[phased] += 4
        codes[phased & (dosage == 1) & (left == 0)] = 7
        return Projection(dosage, codes, phase if explicit else None, conflict, capped, raw)
