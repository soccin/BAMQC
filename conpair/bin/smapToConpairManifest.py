#!/usr/bin/env python3
"""Convert an smap (Sarek mapping) manifest into a conpair manifest.

Usage: smapToConpairManifest.py SMAP BAMDIR > conpair_manifest.csv

The smap manifest is a CSV with at least the columns sample and patient.
Each sample's BAM is found by searching BAMDIR recursively for
<sample>.recal.bam, else <sample>.bam; exactly one match is required,
with an index beside it.

Writes a CSV with the columns sample, bam, individual to stdout, for
runConpairCohort.sh; individual is the smap patient. Every problem is
reported to stderr before exiting 1, and nothing is written to stdout
then.
"""

import argparse
import csv
import os
import re
import sys
from pathlib import Path

SAMPLE_RE = re.compile(r"^[A-Za-z0-9._-]+$")
BAM_SUFFIXES = (".recal.bam", ".bam")
REQUIRED_COLUMNS = ("sample", "patient")


def parse_args() -> argparse.Namespace:
    """Parse the command line.

    Returns:
        The parsed arguments: smap (Path) and bamdir (Path).
    """
    parser = argparse.ArgumentParser(
        description=(__doc__ or "").split("\n\n", 2)[-1],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("smap", type=Path, help="smap manifest CSV")
    parser.add_argument(
        "bamdir", type=Path, help="directory searched recursively for BAMs"
    )
    return parser.parse_args()


def read_smap(path: Path) -> list[dict[str, str]]:
    """Read an smap manifest.

    Args:
        path: The smap manifest CSV.

    Returns:
        One dict per non-empty row, keys and values stripped of spaces.

    Raises:
        ValueError: If a required column is missing.
    """
    with path.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        columns = [c.strip() for c in reader.fieldnames or []]
        missing = [c for c in REQUIRED_COLUMNS if c not in columns]
        if missing:
            raise ValueError(f"{path}: missing column(s) {', '.join(missing)}")
        rows = []
        for row in reader:
            row = {
                k.strip(): (v or "").strip()
                for k, v in row.items()
                if k is not None
            }
            if any(row.values()):
                rows.append(row)
    return rows


def index_bams(bamdir: Path) -> dict[str, list[Path]]:
    """Find every BAM under a directory.

    Symlinks to files are included; symlinked directories are not
    followed.

    Args:
        bamdir: Directory to search recursively.

    Returns:
        BAM paths keyed by file name.
    """
    bams: dict[str, list[Path]] = {}
    for dirpath, _, filenames in os.walk(bamdir):
        for name in filenames:
            if name.endswith(".bam"):
                bams.setdefault(name, []).append(
                    Path(dirpath, name).absolute()
                )
    return bams


def find_bam(sample: str, bams: dict[str, list[Path]]) -> Path:
    """Pick the one BAM for a sample.

    Args:
        sample: Sample ID.
        bams: BAM paths keyed by file name, from index_bams().

    Returns:
        The sample's BAM.

    Raises:
        ValueError: If no BAM, more than one BAM, or no index is found.
    """
    for suffix in BAM_SUFFIXES:
        matches = bams.get(sample + suffix, [])
        if len(matches) > 1:
            listing = " ".join(str(m) for m in sorted(matches))
            raise ValueError(f"{sample}: more than one BAM: {listing}")
        if matches:
            bam = matches[0]
            real = bam.resolve()
            if not (
                Path(f"{real}.bai").is_file()
                or real.with_suffix(".bai").is_file()
            ):
                raise ValueError(f"{sample}: no index beside {real}")
            return bam
    names = " or ".join(sample + s for s in BAM_SUFFIXES)
    raise ValueError(f"{sample}: no {names}")


def main() -> int:
    """Convert the manifest and write it to stdout.

    Returns:
        Exit status: 0 on success, 1 on any error.
    """
    args = parse_args()
    if not args.bamdir.is_dir():
        print(f"ERROR: not a directory: {args.bamdir}", file=sys.stderr)
        return 1
    try:
        rows = read_smap(args.smap)
    except (OSError, ValueError) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1

    bams = index_bams(args.bamdir)
    errors = []
    out = []
    seen: set[str] = set()
    for row in rows:
        sample, patient = row["sample"], row["patient"]
        if not SAMPLE_RE.match(sample):
            errors.append(f"bad sample ID [{sample}]: use [A-Za-z0-9._-]")
            continue
        if sample in seen:
            errors.append(f"{sample}: duplicate sample")
            continue
        seen.add(sample)
        try:
            out.append((sample, str(find_bam(sample, bams)), patient))
        except ValueError as err:
            errors.append(str(err))

    if not out and not errors:
        errors.append(f"{args.smap}: no samples")
    if errors:
        for err in errors:
            print(f"ERROR: {err}", file=sys.stderr)
        return 1

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("sample", "bam", "individual"))
    writer.writerows(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
