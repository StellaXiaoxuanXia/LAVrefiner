from setuptools import setup, find_packages

# Install the same two implementations selected by the study workflow.
non_str = "reproduction/refinement/vendor/non_str_stage"
str_stage = "reproduction/refinement/vendor/str_stage"

setup(
    name="LAVrefiner",
    version="0.3.0",
    packages=find_packages(where=non_str) + find_packages(where=str_stage),
    package_dir={
        "LAVrefiner": f"{non_str}/LAVrefiner",
        "SVrefiner": f"{str_stage}/SVrefiner",
    },
    install_requires=[
        "pandas>=1.3.0",
        "numpy>=1.20.0",
        "pysam>=0.16.0",
        "biopython>=1.79",
        "click>=8.0.0",
        "tqdm>=4.65.0",
        "Levenshtein>=0.25.1"
    ],
    entry_points={
        "console_scripts": [
            "lavrefiner=LAVrefiner.cli:cli",
            "SVrefiner=SVrefiner.cli:cli",
        ],
    },
    author="PeixiongYuan & JuntengWu",
    author_email="yuanpeixiong@westlake.edu.cn & fenglostmet@tju.edu.cn",
    description="Refine overlapping length-altering variants in VCF files",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/StellaXiaoxuanXia/LAVrefiner",
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.8",
)
