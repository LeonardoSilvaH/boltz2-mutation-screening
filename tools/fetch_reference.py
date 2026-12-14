#!/usr/bin/env python3
"""Rebuild data/reference/uniprot.tsv: the canonical sequence for every gene.

Mutation names in this dataset ("pS252W") are numbered against the UniProt
canonical sequence. Taking the wild-type sequence from a model instead is only
safe when that model *is* the canonical sequence -- and two of the 37 here are
not: FGFR2's wild type is the IIIb splice isoform (P21802-18, 820 aa) while its
mutant was modelled on canonical P21802 (821 aa), and MYC's wild type is missing
Q11, which shifts every position after it by one.

Accessions are chosen by matching the wild-type model's sequence first, then the
primary gene name, because a gene-name search alone is not reliable: 'SMO'
returns SMOX (spermine oxidase) ahead of the real SMO.

    python tools/fetch_reference.py --root data/consolidated_projects
"""

from __future__ import annotations

import argparse
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "boltz2"))
from common import REFERENCE_RELPATH, iter_gene_dirs, load_variants  # noqa: E402

FIELDS = "accession,id,gene_primary,length,sequence"


def query(gene: str, timeout: float) -> list[list[str]]:
    q = f"gene:{gene} AND organism_id:9606 AND reviewed:true"
    url = ("https://rest.uniprot.org/uniprotkb/search?query="
           + urllib.parse.quote(q) + f"&fields={FIELDS}&format=tsv&size=25")
    with urllib.request.urlopen(url, timeout=timeout) as response:
        lines = response.read().decode().splitlines()[1:]
    return [line.split("\t") for line in lines if line.strip()]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True, help="consolidated_projects directory")
    ap.add_argument("--timeout", type=float, default=40.0)
    ap.add_argument("--sleep", type=float, default=0.15, help="pause between queries")
    args = ap.parse_args()

    rows, notes = [], []
    for gene_dir in iter_gene_dirs(args.root):
        gene = gene_dir.name
        wt, _ = load_variants(gene_dir)
        ours = wt.model_sequence if wt else ""
        try:
            candidates = query(gene, args.timeout)
        except Exception as exc:
            notes.append(f"{gene}: query failed: {exc}")
            continue

        pick = next((c for c in candidates if c[4] == ours), None)
        how = "sequence match"
        if pick is None:
            pick = next((c for c in candidates if c[2].upper() == gene.upper()), None)
            how = "primary gene name"
        if pick is None and candidates:
            pick, how = candidates[0], "first hit"
        if pick is None:
            notes.append(f"{gene}: no reviewed human entry found")
            continue

        accession, entry, _, _, sequence = pick
        rows.append((gene, accession, entry, sequence))
        if sequence != ours:
            notes.append(
                f"{gene}: wild-type model {len(ours)} aa != {accession} canonical "
                f"{len(sequence)} aa (chosen by {how}: {entry})"
            )
        time.sleep(args.sleep)

    out = args.root.parent / REFERENCE_RELPATH
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as fh:
        fh.write("gene\taccession\tentry_name\tlength\tsequence\n")
        for gene, accession, entry, sequence in sorted(rows):
            fh.write(f"{gene}\t{accession}\t{entry}\t{len(sequence)}\t{sequence}\n")
    print(f"wrote {len(rows)} entries to {out}")

    if notes:
        print(f"\n{len(notes)} note(s):")
        for line in notes:
            print(f"  - {line}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
