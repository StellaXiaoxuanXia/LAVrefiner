"""Build LAVrefiner wheels offline from pinned MAFFT 7.526 packages.

See docs/mafft.md. Linux builds also require zstd on the build host.
The builder never runs a program extracted from an input archive.
"""
import argparse
import hashlib
import io
import os
from pathlib import Path, PurePosixPath
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
import zipfile

SOURCE = Path(__file__).resolve().parents[1]
PREFIX = "LAVrefiner/vendor/mafft"
LICENSE_SHA = "0b26510647a18c7796ac9e0c1478365260c8d335383df603fe37729e7f8d5f44"
LINUX = "manylinux_2_17_x86_64"
MACOS = "macosx_12_0_universal2"
CONDA_NAME = "mafft-7.526-h4bc722e_0.conda"
CONDA_SHA = "e307b4d817c5f1d1173896d8d54b1b11761b0fc7889bf618ff59dd6407b11d36"
NOTICES = SOURCE / "docs" / "MAFFT-NOTICES.txt"
TARGETS = {
    LINUX: ("mafft-7.526-linux.tgz", "mafft-linux64",
        "bf59d016f1b2030bc7fc83b7715ae1f0823570de3bd059c26eb522a72f9c2952"),
    MACOS: ("mafft-7.526-mac.zip", "mafft-mac",
        "704e0d2284f87b1b40e7f065359880967649136d4d328809b00288e2370be71f"),
}


def verified(path, sha):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != sha:
        raise ValueError(f"Unexpected SHA-256 for {path}: {digest}")
    print(f"{path.name} SHA-256 {digest}", flush=True)
    return path


def members(path):
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            for entry in archive.infolist():
                if not entry.is_dir():
                    yield entry.filename, archive.read(entry)
    else:
        with tarfile.open(path, "r:gz") as archive:
            for entry in archive:
                if entry.isfile():
                    yield entry.name, archive.extractfile(entry).read()


def conda_members(path):
    """Read the two zstd-compressed tar streams without installing Conda."""
    zstd = shutil.which("zstd")
    if not zstd:
        raise RuntimeError("Install zstd on the build host for the Linux wheel.")
    with zipfile.ZipFile(path) as package:
        for kind in ("info", "pkg"):
            member = f"{kind}-{path.stem}.tar.zst"
            raw = subprocess.run([zstd, "-q", "-d", "-c", "--memory=40MB"],
                                 input=package.read(member), stdout=subprocess.PIPE,
                                 check=True).stdout
            with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as archive:
                for entry in archive:
                    if entry.isfile():
                        yield entry.name, archive.extractfile(entry).read()


def check_linux_helper(name, data):
    """Check the pinned ELF64 x86-64 files without a host-specific loader."""
    if data[:6] != b"\x7fELF\x02\x01" or struct.unpack_from("<H", data, 18)[0] != 62:
        raise ValueError(f"Expected x86-64 ELF: {name}")
    offset, = struct.unpack_from("<Q", data, 32)
    size, count = struct.unpack_from("<HH", data, 54)
    types = {struct.unpack_from("<I", data, offset + i * size)[0] for i in range(count)}
    # PT_DYNAMIC and PT_INTERP distinguish these files from the static originals.
    if not {2, 3} <= types or b"libc.so.6\0" not in data or b"GLIBC_PRIVATE" in data:
        raise ValueError(f"Expected dynamic system libc linkage: {name}")


def install_linux_helpers(dest, package):
    libexec = dest / "mafftdir/libexec"
    # Keep the portable shell scripts and Go client. Never mix C builds.
    expected = {p.name for p in libexec.iterdir()
                if p.name != "dash_client" and p.read_bytes().startswith(b"\x7fELF")}
    helpers = {}
    license_text = None
    for name, data in conda_members(verified(package, CONDA_SHA)):
        path = PurePosixPath(name)
        if name == "info/licenses/license":
            license_text = data
        elif path.parent == PurePosixPath("libexec/mafft") and path.name in expected:
            check_linux_helper(name, data)
            helpers[path.name] = data
    if len(expected) != 32 or helpers.keys() != expected or not license_text:
        raise ValueError("Incomplete MAFFT 7.526 C helper set or missing license")
    for name, data in helpers.items():
        program = libexec / name
        program.write_bytes(data)
        program.chmod(0o755)
    (dest / "LICENSE.conda-forge-MAFFT.txt").write_bytes(license_text)
    shutil.copyfile(NOTICES, dest / NOTICES.name)


def stage(source, archive, folder, license_path, tag):
    dest = source / PREFIX
    dest.mkdir(parents=True)
    shutil.copyfile(license_path, dest / "LICENSE.txt")
    (dest / "platform.txt").write_text(tag + "\n")
    for name, data in members(archive):
        if not name.startswith(folder + "/"):
            continue
        relative = PurePosixPath(name).relative_to(folder)
        if ".." in relative.parts:
            raise ValueError(name)
        if str(relative) not in ("mafft.bat", "mafftdir/bin/mafft") and (
                relative.parent != PurePosixPath("mafftdir/libexec")):
            continue
        file = dest / relative
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_bytes(data)
        file.chmod(0o755 if data.startswith((b"#!", b"\x7fELF", b"\xca\xfe\xba\xbe")) else 0o644)
    if tag == LINUX:
        install_linux_helpers(dest, archive.parent / CONDA_NAME)
    for name in ("mafft.bat", "mafftdir/bin/mafft", "mafftdir/libexec/version",
                 "mafftdir/libexec/tbfast"):
        if not (dest / name).stat().st_mode & 0o111:
            raise ValueError(f"Missing executable bit on {name}")


def build(inputs, output, tag):
    name, folder, sha = TARGETS[tag]
    archive = verified(inputs / name, sha)
    license_path = verified(inputs / "license.txt", LICENSE_SHA)
    with tempfile.TemporaryDirectory(prefix="lav-wheel-") as tmp:
        work = Path(tmp)
        for file in ("setup.py", "LICENSE", "README.md"):
            shutil.copyfile(SOURCE / file, work / file)
        shutil.copytree(SOURCE / "LAVrefiner", work / "LAVrefiner",
                        ignore=shutil.ignore_patterns("vendor", "__pycache__", "*.pyc", ".DS_Store"))
        stage(work, archive, folder, license_path, tag)
        cmd = [sys.executable, "-m", "pip", "wheel", "--no-index", "--no-deps",
               "--no-build-isolation", "--no-cache-dir", "--wheel-dir", "dist", "."]
        print("Building", tag, cmd, flush=True)
        subprocess.run(cmd, cwd=work, check=True)
        wheel, = (work / "dist").glob(f"*-py3-none-{tag}.whl")
        with zipfile.ZipFile(wheel) as z:
            metadata, = (f for f in z.namelist() if f.endswith(".dist-info/WHEEL"))
            headers = z.read(metadata).decode().splitlines()
            if "Root-Is-Purelib: false" not in headers or f"Tag: py3-none-{tag}" not in headers:
                raise ValueError(headers)
            for path in (work / PREFIX).rglob("*"):
                if path.is_file():
                    member = path.relative_to(work).as_posix()
                    mode = z.getinfo(member).external_attr >> 16
                    if z.read(member) != path.read_bytes() or (mode ^ path.stat().st_mode) & 0o111:
                        raise ValueError(f"Corrupt content or permissions: {member}")
        output.mkdir(parents=True, exist_ok=True)
        with (output / wheel.name).open("xb") as stream, wheel.open("rb") as binary:
            shutil.copyfileobj(binary, stream)
        print("Verified", output / wheel.name, hashlib.sha256(wheel.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path("dist"))
    parser.add_argument("--target", choices=("all", "linux", "macos"), default="all")
    args = parser.parse_args()
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1704067200")
    selected = {"all": TARGETS, "linux": (LINUX,), "macos": (MACOS,)}
    for target in selected[args.target]:
        build(args.upstream, args.out, target)
    notice = args.out / NOTICES.name
    if notice.exists() and notice.read_bytes() != NOTICES.read_bytes():
        raise FileExistsError(f"Different notices already exist: {notice}")
    if not notice.exists():
        shutil.copyfile(NOTICES, notice)
