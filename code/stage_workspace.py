#!/usr/bin/env python3
"""Stage portable historical scripts in a caller-owned analysis workspace."""
from argparse import ArgumentParser
import csv
from pathlib import Path
import shutil
import tomllib

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = ArgumentParser(description=__doc__)
    location = parser.add_mutually_exclusive_group(required=True)
    location.add_argument("--config", type=Path)
    location.add_argument("--workspace", type=Path)
    args = parser.parse_args()
    if args.config:
        path = args.config.resolve()
        with path.open("rb") as stream:
            workspace = (path.parent / tomllib.load(stream)["workspace"]).resolve()
    else:
        workspace = args.workspace.resolve()
    if workspace == ROOT or ROOT in workspace.parents:
        parser.error("The historical workspace must be outside the release repository.")
    workspace.mkdir(parents=True, exist_ok=True)
    with (ROOT / "code/stage_index.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["stage_by_default"] != "yes":
                continue
            source = ROOT / row["release_script"]
            target = workspace / row["runtime_relative_path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists() and target.read_bytes() != source.read_bytes():
                parser.error(f"Refusing to overwrite a different script at {target}")
            if not target.exists():
                shutil.copy2(source, target)
    for directory in ("private_inputs/downloads", "private_inputs/exposure_sources", "private_inputs/decode",
                      "private_inputs/hermes2", "private_inputs/liftover", "work/b1/inputs", "outputs"):
        (workspace / directory).mkdir(parents=True, exist_ok=True)
    print(f"Staged scripts in {workspace}")

if __name__ == "__main__":
    main()
