"""Isolated QC/CN imports; never substitutes a globally installed package."""
import argparse
import pathlib
import sys

def main():
    p = argparse.ArgumentParser()
    p.add_argument('stage', choices=['QC', 'QC_STR', 'dosage'])
    p.add_argument('arguments', nargs=argparse.REMAINDER)
    a = p.parse_args()
    reproduction = pathlib.Path(__file__).resolve().parents[1]
    # The study used the top-level package for STR QC and both dosage runs.
    source = (reproduction / 'refinement/vendor/non_str_stage'
              if a.stage == 'QC' else reproduction.parent)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(source))
    from LAVrefiner import cli
    if pathlib.Path(cli.__file__).resolve() != source / 'LAVrefiner/cli.py':
        raise RuntimeError('Unexpected LAVrefiner source: ' + str(cli.__file__))
    print('Frozen source:', cli.__file__, flush=True)
    cli.cli.main(args=['QC' if a.stage=='QC_STR' else a.stage]+a.arguments, standalone_mode=False)

if __name__ == '__main__': main()
