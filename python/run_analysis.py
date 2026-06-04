"""
Analysis runner.

Copies simulation CSVs from the Geant4 build directory and runs
each analysis script in order.

    python run_analysis.py                      # auto-detects build dir
    python run_analysis.py --data path/to/csvs  # explicit data directory
    python run_analysis.py --script 05          # run one script by prefix
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE       = Path(__file__).parent
BUILD_DIRS = [
    HERE / "../out/build/x64-Release",
    HERE / "../out/build/x64-Debug",
]

PIPELINE = [
    ("01-analytic-shower-profile.py",  []),
    ("02-neutron-flux-scan-v1.py",     ["graded_calorimeter_proposal.csv"]),
    ("03-neutron-flux-scan-v2.py",     ["graded_calorimeter_proposal.csv"]),
    ("04-neutron-flux-scan-final.py",  ["graded_calorimeter_proposal.csv"]),
    ("05-em-resolution-analysis.py",   ["scan_events.csv"]),
]


def find_build_dir():
    for d in BUILD_DIRS:
        if d.exists():
            return d.resolve()
    return None


def copy_csvs(data_dir: Path):
    copied = []
    for csv in data_dir.glob("*.csv"):
        dest = HERE / csv.name
        if not dest.exists() or dest.stat().st_mtime < csv.stat().st_mtime:
            shutil.copy2(csv, dest)
            copied.append(csv.name)
    return copied


def missing_inputs(patterns: list[str]) -> list[str]:
    return [p for p in patterns if not glob.glob(str(HERE / p))]


def run_script(script: str) -> bool:
    print(f"\n{'─' * 60}")
    print(f"  {script}")
    print(f"{'─' * 60}")
    env = os.environ.copy()
    env["MPLBACKEND"] = "Agg"   # non-interactive: save files, don't open windows
    result = subprocess.run(
        [sys.executable, HERE / script],
        cwd=HERE,   # scripts resolve CSV names relative to their own folder
        env=env,
    )
    return result.returncode == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data",   metavar="DIR",    help="directory containing simulation CSV files")
    parser.add_argument("--script", metavar="PREFIX", help="run only the script starting with this prefix")
    args = parser.parse_args()

    data_dir = Path(args.data).resolve() if args.data else find_build_dir()

    if data_dir and data_dir.exists():
        copied = copy_csvs(data_dir)
        if copied:
            print(f"Copied from {data_dir}:")
            for f in copied:
                print(f"  {f}")
    else:
        print("No build directory found. Using CSVs already in this folder.")
        print("Run the Geant4 simulation first, or pass --data <path>.")

    pipeline = PIPELINE
    if args.script:
        pipeline = [(s, p) for s, p in PIPELINE if s.startswith(args.script)]
        if not pipeline:
            print(f"No script matching '{args.script}'. Available:")
            for s, _ in PIPELINE:
                print(f"  {s}")
            sys.exit(1)

    passed, skipped, failed = [], [], []

    for script, patterns in pipeline:
        missing = missing_inputs(patterns)
        if missing:
            print(f"\n  skip  {script}")
            print(f"        missing: {', '.join(missing)}")
            skipped.append(script)
            continue

        if run_script(script):
            passed.append(script)
        else:
            failed.append(script)

    print(f"\n{'═' * 60}")
    print(f"  passed {len(passed)}   skipped {len(skipped)}   failed {len(failed)}")
    if skipped:
        print(f"\n  Missing CSVs — run the Geant4 sims first:")
        print(f"    sim08 → scan_events.csv")
        print(f"    sim06 → graded_calorimeter_proposal.csv")
    print(f"{'═' * 60}\n")

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
