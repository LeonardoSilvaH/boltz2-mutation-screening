#!/usr/bin/env python3
"""Rebuild the mutant models that are not clean single substitutions of their wild type.

qc_structures.py blocks on a mutant whose modelled sequence does not equal its
wild type with exactly one residue changed. Three such models exist here:

    FGFR2/pS252W   821 aa, modelled on a different isoform than its wild type
    KIT/pD816Y     869 aa, truncated -- the last 107 residues are missing
    MYC/pP74A      454 aa, one residue longer than its wild type

This script rebuilds each one: it takes that gene's own wild-type sequence,
applies the substitution named in the directory, folds the result with Boltz, and
installs the new model in place of the old one (which is kept alongside with a
.superseded suffix). Nothing else in the dataset is touched.

A note on numbering. The substitution is applied at the position in the *wild-type
model's own* sequence. Where a wild-type model is itself missing a residue, that
position may not be the one the name refers to -- MYC's wild type has prolines at
both 73 and 74, so `--position MYC/pP74A=73` is there to say which is meant.

    python tools/fix_broken_mutants.py --root data/consolidated_projects --dry-run
    python tools/fix_broken_mutants.py --root data/consolidated_projects --work boltz2_work
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "boltz2"))
from common import extract_sequence, iter_gene_dirs, load_variants  # noqa: E402

MUTATION_RE = re.compile(r"^p\.?([A-Z])(\d+)([A-Z])$")


def parse_mutation(name: str) -> tuple[str, int, str] | None:
    """``"pS252W"`` -> ``("S", 252, "W")``; None if the name is not that shape."""
    match = MUTATION_RE.match(name)
    return (match.group(1), int(match.group(2)), match.group(3)) if match else None

YAML = """version: 1
sequences:
  - protein:
      id: A
      sequence: {sequence}
"""


def is_clean_substitution(wt: str, mutant: str) -> bool:
    return len(wt) == len(mutant) and sum(a != b for a, b in zip(wt, mutant)) == 1


def target_sequence(wt_sequence: str, variant_name: str, position: int | None) -> tuple[str, str]:
    """Return (sequence, description) for one variant, or raise ValueError."""
    parsed = parse_mutation(variant_name)
    if parsed is None:
        raise ValueError(f"{variant_name!r} is not a single-substitution name like 'pS252W'")
    ref, named_pos, alt = parsed
    pos = position or named_pos
    if not 1 <= pos <= len(wt_sequence):
        raise ValueError(f"position {pos} is outside the {len(wt_sequence)}-residue wild type")
    found = wt_sequence[pos - 1]
    if found != ref:
        raise ValueError(
            f"wild type has {found} at position {pos}, not the {ref} the name claims"
            + ("" if position else "; pass --position to say which residue is meant")
        )
    note = f"{ref}{pos}{alt}" + (f" (named {ref}{named_pos}{alt})" if pos != named_pos else "")
    return wt_sequence[: pos - 1] + alt + wt_sequence[pos:], note


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True, help="consolidated_projects directory")
    ap.add_argument("--work", type=Path, default=Path("boltz2_work"), help="scratch directory")
    ap.add_argument("--position", action="append", default=[], metavar="GENE/VARIANT=N",
                    help="apply the substitution at position N instead (repeatable)")
    ap.add_argument("--dry-run", action="store_true", help="write the sequences, fold nothing")
    ap.add_argument("--keep-going", action="store_true", help="do not stop at the first failure")
    args = ap.parse_args()

    overrides: dict[str, int] = {}
    for item in args.position:
        key, _, value = item.partition("=")
        if not value.isdigit():
            print(f"ERROR: --position wants GENE/VARIANT=N, got {item!r}", file=sys.stderr)
            return 2
        overrides[key] = int(value)

    broken: list[tuple[Path, str, str, str]] = []   # (gene_dir, variant name, pdb, target)
    for gene_dir in iter_gene_dirs(args.root):
        wt, mutants = load_variants(gene_dir)
        if wt is None:
            continue
        for variant in mutants:
            if is_clean_substitution(wt.sequence, variant.sequence):
                continue
            key = f"{gene_dir.name}/{variant.name}"
            try:
                sequence, note = target_sequence(wt.sequence, variant.name, overrides.get(key))
            except ValueError as exc:
                print(f"  {key}: cannot rebuild -- {exc}", file=sys.stderr)
                if not args.keep_going:
                    return 1
                continue
            broken.append((variant.pdb, key, note, sequence))
            print(f"  {key}: model {len(variant.sequence)} aa -> rebuild as wild type + {note} "
                  f"({len(sequence)} aa)")

    if not broken:
        print("Nothing to rebuild: every mutant is already a clean single substitution.")
        return 0

    fix_dir = args.work / "fix"
    fix_dir.mkdir(parents=True, exist_ok=True)
    (fix_dir / "targets.fasta").write_text(
        "".join(f">{key} {note}\n{seq}\n" for _, key, note, seq in broken)
    )
    jobs = fix_dir / "jobs"
    jobs.mkdir(exist_ok=True)
    for _, key, _, sequence in broken:
        (jobs / f"{key.replace('/', '__')}.yaml").write_text(YAML.format(sequence=sequence))
    print(f"\n{len(broken)} sequence(s) written to {fix_dir/'targets.fasta'}")

    if args.dry_run:
        print("Dry run: nothing folded, nothing replaced.")
        return 0

    out = fix_dir / "out"
    print(f"\nFolding {len(broken)} structure(s) with Boltz...", flush=True)
    result = subprocess.run(
        ["boltz", "predict", str(jobs), "--out_dir", str(out), "--use_msa_server",
         "--output_format", "pdb", "--accelerator", "gpu"],
        check=False,
    )
    if result.returncode != 0:
        print("boltz predict failed; nothing was replaced.", file=sys.stderr)
        return 1

    predictions = out / "boltz_results_jobs" / "predictions"
    failures = 0
    for old_pdb, key, note, sequence in broken:
        stem = key.replace("/", "__")
        new = next(iter(sorted((predictions / stem).glob(f"{stem}_model_0.pdb"))), None)
        if new is None:
            print(f"  {key}: no model produced, keeping the old file", file=sys.stderr)
            failures += 1
            continue
        got, _ = extract_sequence(new)
        if got != sequence:
            print(f"  {key}: folded sequence does not match the target "
                  f"({len(got)} vs {len(sequence)} aa), keeping the old file", file=sys.stderr)
            failures += 1
            continue
        shutil.move(str(old_pdb), str(old_pdb) + ".superseded")
        shutil.copy2(new, old_pdb)
        print(f"  {key}: replaced with wild type + {note}")

    print("\nRe-run qc_structures.py to confirm.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
