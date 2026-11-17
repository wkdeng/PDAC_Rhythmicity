#!/usr/bin/env python3
"""Command-line adapter used by R and Python publication notebooks."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.pdac150_cohort import verify_prepared_data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path)
    parser.add_argument("--require-events", action="store_true")
    parser.add_argument("--require-enrichment", action="store_true")
    args = parser.parse_args()
    proof = verify_prepared_data(args.project_root, args.data_dir, args.require_events, args.require_enrichment)
    print(f"PDAC150 cohort and {len(proof['products'])} RNA product hashes verified")


if __name__ == "__main__":
    main()
