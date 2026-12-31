from pathlib import Path

from setuptools import Distribution, find_packages, setup


# Only the isolated staging tree created by scripts/build_mafft_wheels.py
# contains a vendored runtime. Source builds remain platform independent.
wheel_options = {}
mafft = Path(__file__).parent / "LAVrefiner" / "vendor" / "mafft"
if mafft.is_dir():
    from setuptools.command.bdist_wheel import bdist_wheel

    target = (mafft / "platform.txt").read_text().strip()

    class BinaryDistribution(Distribution):
        def has_ext_modules(self):
            return True  # Install into platlib, even though no Python ABI is involved.

    class PlatformWheel(bdist_wheel):
        def get_tag(self):
            return ("py3", "none", target)

    wheel_options = dict(
        distclass=BinaryDistribution,
        cmdclass={"bdist_wheel": PlatformWheel},
        package_data={"LAVrefiner": [
            "vendor/mafft/*", "vendor/mafft/mafftdir/bin/*",
            "vendor/mafft/mafftdir/libexec/*",
        ]},
        zip_safe=False,
    )

setup(
    name="LAVrefiner",
    version="0.4.0",
    packages=find_packages(),
    install_requires=[
        "pandas>=1.3.0",
        "numpy>=1.20.0",
        "pysam>=0.16.0",
        "biopython>=1.79",
        "click>=8.0.0",
        "tqdm>=4.65.0",
        "RapidFuzz>=3.9.0,<4",
    ],
    entry_points={
        "console_scripts": [
            "lavrefiner=LAVrefiner.cli:cli",
        ],
    },
    author="PeixiongYuan & JuntengWu",
    author_email="yuanpeixiong@westlake.edu.cn & fenglostmet@tju.edu.cn",
    description="A Python tool for refined Length-Altering Variants (rLAVs)",
    url="https://github.com/StellaXiaoxuanXia/LAVrefiner",
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: POSIX :: Linux",
        "Operating System :: MacOS :: MacOS X",
    ],
    python_requires=">=3.12",
    **wheel_options,
)
