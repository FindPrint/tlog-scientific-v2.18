"""Offline pancreas extension. Pass the directory containing inputs from sources.json."""
import argparse
from pathlib import Path

from extension import analyse_clinical, verify_inputs
import geo

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path)
    args = parser.parse_args()
    verify_inputs(args.inputs)
    analyse_clinical(args.inputs)
    geo.main(args.inputs)
