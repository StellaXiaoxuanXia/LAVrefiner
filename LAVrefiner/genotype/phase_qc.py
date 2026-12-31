"""Optional input diagnostics. Never modify calls or decide which source is true."""
import json
from collections import Counter
from itertools import islice
from pathlib import Path

import numpy as np
import pysam

from .projection import Projector, _IMPLICIT
from ..utils.logging_utils import get_logger

logger = get_logger(__name__)


def _pairs(variants):
    # Input is sorted by POS. A shared DEL anchor is not a deleted base.
    for i, a in enumerate(variants):
        for j in range(i + 1, len(variants)):
            b = variants[j]
            if b.start > a.end:
                break
            if a.start == a.end == b.start == b.end:
                yield i, j, "ins"
            elif a.end > a.start and b.end > b.start and b.start < a.end:
                if (a.start, a.end) == (b.start, b.end):
                    yield i, j, "equal"
                elif a.start == b.start or a.end >= b.end:
                    yield i, j, "nested"
                else:
                    yield i, j, "partial"
            elif b.start == b.end and a.start < b.start < a.end:
                yield i, j, "internal"


def _scan(project, group):
    comparable = np.zeros(project.n, dtype=bool)
    flagged = np.zeros_like(comparable)
    counts = Counter()
    for i, j, kind in _pairs(group.variants):
        counts[kind + "_pairs"] += 1
        if project._phase is None:
            continue
        valid = (project.phase[i] >= _IMPLICIT) & (project.phase[i] == project.phase[j])
        left = project.left
        risk = valid & (((left[i] == 1) & (left[j] == 1)) |
                        ((project.x[i] > left[i]) & (project.x[j] > left[j])))
        comparable |= valid
        flagged |= risk
        counts["comparable_pair_samples"] += int(valid.sum())
        counts["risk_pair_samples"] += int(risk.sum())
        counts[kind + "_risk_pair_samples"] += int(risk.sum())
        if risk.any():
            logger.warning("[INPUT_PHASE] group=%s type=%s source_rows=%d,%d risk=%d comparable=%d",
                           group.name, kind, group.variants[i].source_row, group.variants[j].source_row,
                           risk.sum(), valid.sum(), extra={"detail_only": True})
    counts.update(groups=1, risk_groups=int(flagged.any()), comparable_group_samples=int(comparable.sum()),
                  risk_group_samples=int(flagged.sum()))
    return counts


def check_groups(out, groups):
    """Re-read oLAV one group at a time, including groups skipped for alignment."""
    counts = Counter(groups=0, risk_groups=0, comparable_group_samples=0, risk_group_samples=0,
                     comparable_pair_samples=0, risk_pair_samples=0)
    with pysam.VariantFile(str(Path(out) / "oLAV.vcf")) as vcf:
        rows = iter(vcf)
        for group in groups:
            size = len(group.variants)
            calls = Projector(islice(rows, size), len(vcf.header.samples), row_count=size)
            counts.update(_scan(calls, group))
            del calls
        if next(rows, None) is not None:
            raise ValueError("Unexpected oLAV rows in phase QC")
    (Path(out) / "phase_qc.json").write_text(json.dumps(counts, indent=2, sort_keys=True) + "\n")
    if counts["risk_groups"]:
        logger.warning("WARNING  [INPUT_PHASE] %d/%d groups with same-haplotype ALT pairs. "
                       "Review source GT and PS. Details: %s", counts["risk_groups"],
                       counts["groups"], (Path(out) / "pipeline_error.log").resolve())
