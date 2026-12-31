"""Preview expensive mixed groups. Keep the original partition for VCF replay."""
import json
from pathlib import Path

from ..exceptions import InputError
from ..utils.logging_utils import get_logger

logger = get_logger(__name__)
LONG_INS_BP = 50_000


def preview(groups, log):
    hits = []
    for group in groups:
        lengths = [len(v.alt[0]) - 1 for v in group.variants if len(v.ref) == 1]
        longest = max(lengths, default=0)
        if longest >= LONG_INS_BP:
            hits.append((longest, group.name, sum(n >= LONG_INS_BP for n in lengths), sum(lengths)))
    for i, (length, name, count, total) in enumerate(sorted(hits, reverse=True)):
        logger.info("[LONG_INS] %s: %d INS >= 50,000 bp, longest=%s bp, total INS=%s bp. "
                    "Default: run all. Check job time or use --exclude %s on run-all or align "
                    "to skip this whole group. %d long group(s). Log: %s",
                    name, count, f"{length:,}", f"{total:,}", name, len(hits), Path(log).resolve(),
                    extra={"log_only": i > 0})


def plan(groups, excluded):
    excluded = set(excluded)
    unknown = excluded.difference(group.name for group in groups)
    if unknown:
        raise InputError("Unknown --exclude Group ID(s): " + ", ".join(sorted(unknown)))
    for group in groups:
        group.excluded = group.name in excluded
    if excluded:
        offset = 1
        for group in groups:
            last = offset + len(group.variants) - 1
            if group.excluded:
                logger.info("[EXCLUDED] %s retained in oLAV rows %d-%d. No alignment, rLAV or matrices.",
                            group.name, offset, last)
            offset = last + 1
    return [group for group in groups if not group.excluded]


def save_plan(out, groups):
    path = Path(out) / "excluded_groups.json"
    skipped = [g.name for g in groups if g.excluded]
    if skipped or path.exists():
        path.write_text(json.dumps(skipped) + "\n")


def load_plan(out, groups):
    path = Path(out) / "excluded_groups.json"
    return plan(groups, json.loads(path.read_text()) if path.exists() else [])
