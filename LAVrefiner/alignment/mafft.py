"""Run MAFFT without exposing an incomplete alignment to later stages."""

import errno
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from Bio import SeqIO

from ..exceptions import AlignmentError
from ..utils.logging_utils import get_logger

logger = get_logger(__name__)
_TRANSIENT = {
    errno.EIO,
    errno.EAGAIN,
    errno.EBUSY,
    errno.EINTR,
    errno.ETIMEDOUT,
    errno.ETXTBSY,
    getattr(errno, "ESTALE", -1),
}
_MAX_ATTEMPTS = 5
_BUNDLED = Path(__file__).resolve().parents[1] / "vendor" / "mafft" / "mafft.bat"


class _TransientFailure(AlignmentError):
    """Wrapper reported a temporary execution or storage error."""


def resolve_mafft(override=None):
    """Use a requested executable, the wheel's portable MAFFT, or a source install's PATH."""
    if override is not None:
        name = os.path.expanduser(os.fspath(override))
        origin = "--mafft"
    elif os.path.lexists(_BUNDLED.parent):
        # A broken installation must not silently switch alignment versions.
        name = str(_BUNDLED)
        origin = "bundled 7.526"
    else:
        name = "mafft"
        origin = "PATH"

    launcher = shutil.which(name)
    if not launcher:
        raise AlignmentError(
            f"Cannot execute MAFFT launcher {name!r} ({origin}). "
            "Check execute permissions, install a bundled wheel, or specify --mafft PATH."
        )
    # Keep symlinks intact as some launchers use their own path to find helpers.
    return os.path.abspath(launcher), origin


def write_fasta_atomic(path, sequences):
    """Write and close beside the destination before publishing the file."""
    path = Path(path)
    stream = tempfile.NamedTemporaryFile(
        mode="w", dir=path.parent, delete=False, prefix=".lav-", suffix=".tmp"
    )
    try:
        with stream:
            for sid, seq in sequences.items():
                stream.write(f">{sid}\n{seq}\n")
        os.replace(stream.name, path)
    finally:
        Path(stream.name).unlink(missing_ok=True)


def parse_fasta(fasta_file):
    sequences = {}
    with open(fasta_file) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in sequences:
                raise AlignmentError(f"Duplicate sequence ID {record.id!r} in {fasta_file}")
            sequences[record.id] = str(record.seq)
    if not sequences:
        raise AlignmentError(f"No FASTA records in {fasta_file}")
    return sequences


def _validate(raw, source):
    aligned = parse_fasta(raw)
    if aligned.keys() != source.keys():
        raise AlignmentError("MAFFT output IDs do not match input IDs")
    if len({len(seq) for seq in aligned.values()}) != 1:
        raise AlignmentError("MAFFT output has unequal sequence lengths")
    for key, seq in aligned.items():
        seq = seq.upper()
        if seq.replace("-", "") != source[key].upper().replace("-", ""):
            raise AlignmentError(f"MAFFT changed the ungapped sequence for {key}")
        aligned[key] = seq
    return aligned


def _diagnostic(log):
    # Keep wrapper diagnostics as well as the final error in long progress logs.
    with log.open("rb") as stream:
        head = stream.read(8192)
        if stream.seek(0, os.SEEK_END) > 16384:
            stream.seek(-8192, os.SEEK_END)
            head += b"\n[... stderr excerpt ...]\n"
        else:
            stream.seek(len(head))
        return (head + stream.read()).decode(errors="replace").strip()


def _attempt(command, scratch, source):
    env = os.environ.copy()
    # MAFFT's wrapper gives MAFFT_TMPDIR priority over TMPDIR.
    env["MAFFT_TMPDIR"] = env["TMPDIR"] = str(scratch)
    if command[0] == str(_BUNDLED):
        env.pop("MAFFT_BINARIES", None)
    elif env.get("MAFFT_BINARIES"):
        env["MAFFT_BINARIES"] = os.path.abspath(env["MAFFT_BINARIES"])
    env["PATH"] = os.pathsep.join(os.path.abspath(p) for p in os.get_exec_path())
    raw, log = scratch / "mafft.fa", scratch / "stderr"
    with raw.open("wb") as out, log.open("wb") as err:
        result = subprocess.run(command, stdout=out, stderr=err, cwd=scratch, env=env)
    if result.returncode:
        message = _diagnostic(log)
        transient = any(
            msg in message.lower()
            for msg in (
                "temporarily unavailable",
                "stale file handle",
                "input/output error",
                "text file busy",
                "timed out",
                "v0.000 !=",
            )
        )
        hint = "Check the MAFFT installation, helper programs and MAFFT_BINARIES."
        failure = _TransientFailure if transient else AlignmentError
        raise failure(f"exit {result.returncode}. {hint}\n{message or '(empty stderr)'}")
    try:
        return _validate(raw, source)
    except (ValueError, AlignmentError) as exc:
        raise AlignmentError(f"Invalid MAFFT output: {exc}\n{_diagnostic(log)}") from exc


def run_mafft(threads, input_fasta, output_fasta, log_dir=None, config=None):
    """Run the original single-threaded command in a private scratch directory."""
    input_fasta, output_fasta = Path(input_fasta).absolute(), Path(output_fasta)
    root = Path(getattr(config, "output_dir", None) or output_fasta.parent).absolute()
    scratch_root = Path(
        os.environ.get("MAFFT_TMPDIR") or os.environ.get("TMPDIR") or root / "mafft_tmp"
    ).absolute()
    error_log = Path(log_dir or root / "alignment_error_logs") / (
        input_fasta.stem + "_mafft_error.log"
    )
    exe = getattr(config, "_mafft_launcher", None)
    source = None
    for attempt in range(1, _MAX_ATTEMPTS + 1):
        try:
            if exe is None:
                exe, _ = resolve_mafft(getattr(config, "mafft", None))
            if source is None:
                source = parse_fasta(input_fasta)
            scratch_root.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=scratch_root, prefix="lav-mafft-") as tmp:
                aligned = _attempt([exe, "--thread", "1", str(input_fasta)], Path(tmp), source)
            write_fasta_atomic(output_fasta, aligned)
            return
        except (OSError, AlignmentError, ValueError) as exc:
            retry = isinstance(exc, _TransientFailure) or (
                isinstance(exc, OSError) and exc.errno in _TRANSIENT
            )
            # A previously resolved executable can briefly vanish on shared storage.
            if isinstance(exc, FileNotFoundError) and exe and exc.filename == exe:
                retry = True
            message = (
                f"MAFFT attempt {attempt} for {input_fasta.name}, "
                f"launcher={exe or getattr(config, 'mafft', None) or '(default)'}: "
                f"{exc}"
            )
            try:
                error_log.parent.mkdir(exist_ok=True, parents=True)
                with error_log.open("a") as stream:
                    stream.write(message + "\n")
            except OSError as log_error:
                message += f" (could not save diagnostics: {log_error})"
            if not retry or attempt == _MAX_ATTEMPTS:
                raise AlignmentError(f"{message}\nDiagnostic path: {error_log}") from exc
            logger.warning("%s. Retrying.", message)
            time.sleep(0.5 * (2 ** (attempt - 1)))
