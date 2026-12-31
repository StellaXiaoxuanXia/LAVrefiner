# MAFFT in the LAVrefiner wheels

Both wheels include the MAFFT 7.526 portable launcher and its helpers under
`LAVrefiner/vendor/mafft`. No separate MAFFT or Conda installation is needed.
Python, Bash and the usual system shell utilities are required.

## Sources and licenses

The [Linux portable archive](https://mafft.cbrc.jp/alignment/software/linuxportable.html)
supplies the launcher, scripts and optional DASH client. The 32 C programs in
`mafftdir/libexec` come from the [conda-forge Linux x86-64 package](https://anaconda.org/conda-forge/mafft/files?version=7.526)
`mafft-7.526-h4bc722e_0.conda`. They use the system GNU C Library (glibc 2.17
or later). The macOS 12+ wheel uses the [Mac portable archive](https://mafft.cbrc.jp/alignment/software/macportable.html),
marked alpha by the MAFFT authors.

Both wheels include the [MAFFT BSD license](https://mafft.cbrc.jp/alignment/software/license.txt)
in `LICENSE.txt` under the directory above. The Linux wheel also includes
`LICENSE.conda-forge-MAFFT.txt` and `MAFFT-NOTICES.txt`. The latter includes
the Go license for the runtime in the optional DASH client and the LGPL
terms for the system GNU C Library used on Linux. LAVrefiner does not
request DASH alignments. Keep [MAFFT-NOTICES.txt](MAFFT-NOTICES.txt)
with both wheels, including the separate notice file for macOS.

## Using the bundled executable

On the compute node run `lavrefiner run-all` with your normal arguments.
For multiple insertions aligned by MAFFT, look for
`MAFFT launcher (bundled 7.526)` in `run-all.log` or `align.log`.
This line records the selected path. A TR-only alignment may never call MAFFT.
For a standard alignment, check the input and output FASTA slices under
`alignment_results/`. Each call uses its own temporary directory and one thread.
The parent process keeps its own environment. The bundled launcher supplies
its own helper path even if `MAFFT_BINARIES` was set in the job.

For a different installation, add `--mafft /absolute/path/to/mafft` to
`run-all` or `align`. A command name is resolved on the job's PATH.
An invalid override or damaged launcher produces an error. Check permissions,
mount execution policy, the helper programs and `alignment_error_logs/`.
Source builds without a vendor directory require an external MAFFT on PATH
or an explicit override. Record its version for reproducibility.

## Rebuilding the wheels

Run these commands from the project root with a fresh output directory,
Python 3.12 or later, pip and setuptools 70.1 or later. Building the Linux
wheel also requires the `zstd` command on the build host.

```bash
mkdir -p upstream
url=https://mafft.cbrc.jp/alignment/software
curl -fsSL "$url/mafft-7.526-linux.tgz" -o upstream/mafft-7.526-linux.tgz
pkg=mafft-7.526-h4bc722e_0.conda
curl -fsSL "https://conda.anaconda.org/conda-forge/linux-64/$pkg" -o "upstream/$pkg"
curl -fsSL "$url/mafft-7.526-mac.zip?signed" -o upstream/mafft-7.526-mac.zip
curl -fsSL "$url/license.txt" -o upstream/license.txt
python scripts/build_mafft_wheels.py --upstream upstream --out dist
```

Use `--target linux` or `--target macos` to build just one platform.
Only the inputs for that platform and `license.txt` are required.
The offline builder verifies pinned SHA-256 digests, checks the Linux helper
set and dynamic linking, and verifies installed paths, execution bits and
wheel tags. It writes `MAFFT-NOTICES.txt` next to the wheels. Check the
target system with an insertion alignment before distributing a new build.
