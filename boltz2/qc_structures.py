#!/usr/bin/env python3
"""Check every structure and ligand before committing GPU time to them.

Reports, per gene:

* missing wild-type, or variant directories with no .pdb;
* wild-type models that disagree with the UniProt canonical sequence in
  data/reference/uniprot.tsv. Mutation names use canonical numbering, so a
  wild type that is a different isoform, or is missing a residue, shifts every
  position after the difference. The canonical sequence is folded instead, and
  this is reported so the substitution being made is never a surprise;
* mutants whose sequence cannot be derived from the wild type and the mutation
  in their directory name -- a name that is not a single substitution, a position
  outside the sequence, or a wild-type residue that contradicts the name. These
  are blocking, because there is then no trustworthy statement of what to fold;
* mutants whose own model disagrees with that derived sequence. These are only
  warnings: the model is not an input to Boltz, so a truncated or shifted model
  does not affect the prediction. It is still worth knowing about;
* unknown residues ('X') in a sequence;
* ligands RDKit cannot parse, and ligands over Boltz-2's 128-atom affinity limit;
* the largest proteins, which are the ones at risk of exhausting GPU memory.

Exits non-zero if any blocking problem is found, so it can gate a run.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    REFERENCE_RELPATH,
    WT_DIRNAME,
    apply_mutation,
    extract_sequence,
    iter_gene_dirs,
    load_variants,
)

AFFINITY_ATOM_LIMIT = 128
AFFINITY_RECOMMENDED = 56


def describe_difference(expected: str, model: str) -> str:
    """Summarise how a variant's own model departs from the sequence to be folded."""
    if len(model) != len(expected):
        extra = len(model) - len(expected)
        how = "truncated by" if extra < 0 else "longer by"
        return f"model is {len(model)} aa, {how} {abs(extra)} vs the {len(expected)} aa folded"
    diffs = [(i + 1, a, b) for i, (a, b) in enumerate(zip(expected, model)) if a != b]
    if not diffs:
        return ""
    shown = ", ".join(f"{a}{i}{b}" for i, a, b in diffs[:5])
    return f"model differs at {len(diffs)} position(s) ({shown}{', ...' if len(diffs) > 5 else ''})"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True, help="consolidated_projects directory")
    ap.add_argument("--gene", action="append", dest="genes", help="restrict to these genes (repeatable)")
    args = ap.parse_args()

    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")

    blocking: list[str] = []
    warnings: list[str] = []
    lengths: list[tuple[int, str]] = []
    n_structures = n_jobs = 0

    for gene_dir in iter_gene_dirs(args.root):
        gene = gene_dir.name
        if args.genes and gene not in args.genes:
            continue

        for sub in sorted(p for p in gene_dir.iterdir() if p.is_dir()):
            if not list(sub.glob("*.pdb")):
                blocking.append(f"{gene}/{sub.name}: no .pdb file")

        wt, mutants = load_variants(gene_dir)
        if wt is None:
            blocking.append(f"{gene}: no {WT_DIRNAME}/ structure -- mutants have nothing to compare against")
        elif not wt.accession:
            warnings.append(
                f"{gene}: no entry in {REFERENCE_RELPATH}, so the wild-type model's own "
                f"sequence is used and mutation numbering cannot be checked against UniProt"
            )
        elif wt.model_sequence != wt.sequence:
            warnings.append(
                f"{gene}: wild-type model is {len(wt.model_sequence)} aa but {wt.accession} "
                f"canonical is {len(wt.sequence)} aa. Folding the canonical sequence, since "
                f"the mutation names are numbered against it"
            )

        for variant in ([wt] if wt else []) + mutants:
            n_structures += 1
            lengths.append((len(variant.sequence), variant.key))
            if "X" in variant.sequence:
                warnings.append(
                    f"{variant.key}: {variant.sequence.count('X')} unknown residue(s) in the sequence"
                )
            if variant.is_wt:
                continue
            if not variant.derived:
                if wt is None:
                    reason = f"no {WT_DIRNAME}/ to derive it from"
                else:
                    try:
                        apply_mutation(wt.sequence, variant.name)
                        reason = "unknown"            # cannot happen; derived would be True
                    except ValueError as exc:
                        reason = str(exc)
                blocking.append(
                    f"{gene}/{variant.name}: cannot derive the sequence -- {reason}; "
                    f"falling back to this model's own sequence"
                )
                continue
            note = describe_difference(variant.sequence, variant.model_sequence)
            if note:
                warnings.append(
                    f"{gene}/{variant.name}: {note}. The folded sequence comes from the "
                    f"wild type plus {variant.name}, so this does not affect the prediction."
                )

        ligands = 0
        for sdf in sorted(gene_dir.glob("*.sdf")):
            mol = next(Chem.ForwardSDMolSupplier(str(sdf)), None)
            if mol is None:
                blocking.append(f"{gene}/{sdf.name}: RDKit cannot parse this SDF")
                continue
            ligands += 1
            n_atoms = Chem.AddHs(mol).GetNumAtoms()
            if n_atoms > AFFINITY_ATOM_LIMIT:
                blocking.append(f"{gene}/{sdf.stem}: {n_atoms} atoms, over the {AFFINITY_ATOM_LIMIT}-atom affinity limit")
            elif n_atoms > AFFINITY_RECOMMENDED:
                warnings.append(f"{gene}/{sdf.stem}: {n_atoms} atoms, above the {AFFINITY_RECOMMENDED}-atom training range")
        n_jobs += ligands * (len(mutants) + (1 if wt else 0))

    print(f"{n_structures} structures, {n_jobs} protein x ligand jobs\n")

    lengths.sort(reverse=True)
    print("largest proteins (GPU memory risk):")
    for length, key in lengths[:5]:
        print(f"  {length:>5} aa  {key}")

    if warnings:
        # Sequence warnings first: with 200+ ligands over the training range, a
        # wild type that disagrees with UniProt would otherwise be truncated away.
        ligand_note = f"-atom training range"
        ranked = ([w for w in warnings if ligand_note not in w]
                  + [w for w in warnings if ligand_note in w])
        print(f"\n{len(warnings)} warning(s):")
        for line in ranked[:30]:
            print(f"  - {line}")
        if len(ranked) > 30:
            print(f"  ... and {len(ranked) - 30} more, all of them ligands above the training range")

    if blocking:
        print(f"\n{len(blocking)} problem(s) to resolve before running:")
        for line in blocking:
            print(f"  - {line}")
        return 1

    print("\nNo blocking problems found.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
