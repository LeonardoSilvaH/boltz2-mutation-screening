"""Shared helpers for the Boltz-2 co-folding pipeline over consolidated_projects.

Expected input layout (one directory per gene)::

    <root>/<GENE>/<DRUG>.sdf           ligands, shared by every variant of the gene
    <root>/<GENE>/wild-type/<X>.pdb    reference structure
    <root>/<GENE>/<VARIANT>/*.pdb      one modelled mutant per directory

Boltz-2 folds from *sequence*, not from a given structure, so the mutation has to
travel in the amino-acid sequence. The wild-type sequence is read back from the CA
atoms of its model (these PDBs carry no SEQRES records).

Each mutant's sequence is then *derived* from the wild type by applying the
substitution named in its directory (``pS252W`` -> S at 252 becomes W), rather
than read from the mutant's own model. The mutant models are independent
AlphaFold runs and some disagree with their wild type -- truncated, or shifted by
an inserted residue -- which would silently fold the wrong protein. The name plus
the wild-type sequence is the more reliable statement of intent, and it also keeps
every mutant exactly the same length as its wild type, which is what lets them
share one MSA. The mutant PDBs remain as provenance, and qc_structures.py reports
where they disagree.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

WT_DIRNAME = "wild-type"
# <root>/../reference/uniprot.tsv, written by tools/fetch_reference.py
REFERENCE_RELPATH = Path("reference") / "uniprot.tsv"
SEP = "__"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # a few modified residues that show up in predicted models
    "MSE": "M", "SEC": "U", "PYL": "O",
}


@lru_cache(maxsize=8)
def load_reference(path: Path) -> dict[str, tuple[str, str]]:
    """Map gene -> (UniProt accession, canonical sequence) from a reference TSV."""
    if not path.exists():
        return {}
    table: dict[str, tuple[str, str]] = {}
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            table[row["gene"]] = (row["accession"], row["sequence"])
    return table


def reference_for(gene_dir: Path) -> tuple[str, str] | None:
    """The reference entry for one gene directory, or None if there is no table."""
    return load_reference(gene_dir.parent.parent / REFERENCE_RELPATH).get(gene_dir.name)


def sanitize(name: str) -> str:
    """Make a token safe for a filename and free of the ``__`` field separator."""
    token = re.sub(r"[^A-Za-z0-9.+-]", "-", name)
    return re.sub(r"-{2,}", "-", token).strip("-")


MUTATION_RE = re.compile(r"^p\.?([A-Z])(\d+)([A-Z])$")


def parse_mutation(name: str) -> tuple[str, int, str] | None:
    """``"pS252W"`` -> ``("S", 252, "W")``; None if the name is not that shape."""
    match = MUTATION_RE.match(name)
    if not match:
        return None
    return match.group(1), int(match.group(2)), match.group(3)


def apply_mutation(wt_sequence: str, name: str) -> str:
    """Return *wt_sequence* with the substitution named by *name* applied.

    Raises ValueError if the name is unparseable, the position falls outside the
    sequence, or the wild-type residue there is not the one the name claims --
    all of which mean the name and the sequence disagree about the numbering, and
    guessing would fold a protein nobody asked for.
    """
    parsed = parse_mutation(name)
    if parsed is None:
        raise ValueError(f"{name!r} is not a single-substitution name like 'pS252W'")
    ref, pos, alt = parsed
    if not 1 <= pos <= len(wt_sequence):
        raise ValueError(f"{name}: position {pos} is outside the {len(wt_sequence)}-residue wild type")
    found = wt_sequence[pos - 1]
    if found != ref:
        raise ValueError(f"{name}: wild type has {found} at position {pos}, not {ref}")
    return wt_sequence[: pos - 1] + alt + wt_sequence[pos:]


def extract_sequence(pdb_path: Path) -> tuple[str, str]:
    """Return ``(sequence, chain_id)`` for the first protein chain in *pdb_path*.

    Reads CA atoms only, keyed by (residue number, insertion code) so that
    alternate locations and duplicated atoms cannot inflate the sequence.
    """
    residues: dict[tuple[int, str], str] = {}
    order: list[tuple[int, str]] = []
    chain_id = ""
    for line in pdb_path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            if line.startswith("ENDMDL"):
                break  # first model only
            continue
        if line[12:16].strip() != "CA":
            continue
        altloc = line[16]
        if altloc not in (" ", "A"):
            continue
        chain = line[21]
        if not chain_id:
            chain_id = chain
        elif chain != chain_id:
            continue  # monomer models only; ignore any extra chains
        key = (int(line[22:26]), line[26])
        if key in residues:
            continue
        residues[key] = AA3TO1.get(line[17:20].strip(), "X")
        order.append(key)
    return "".join(residues[k] for k in order), chain_id or "A"


@dataclass(frozen=True)
class Variant:
    """One modelled structure: a wild-type or a single mutant of a gene."""

    gene: str
    name: str          # directory name, e.g. "pG328E" or "wild-type"
    pdb: Path
    sequence: str      # what gets folded
    is_wt: bool
    model_sequence: str = ""   # what this variant's own PDB contains
    derived: bool = False      # True when `sequence` came from wild type + name
    accession: str = ""        # UniProt entry the wild-type sequence came from

    @property
    def key(self) -> str:
        return f"{self.gene}{SEP}{sanitize(self.name)}"

    @property
    def model_agrees(self) -> bool:
        """Whether this variant's own model matches the sequence being folded."""
        return self.model_sequence == self.sequence


@dataclass(frozen=True)
class Job:
    """One protein-variant x ligand co-folding job."""

    variant: Variant
    drug: str
    smiles: str

    @property
    def name(self) -> str:
        return f"{self.variant.key}{SEP}{sanitize(self.drug)}"


def load_variants(gene_dir: Path) -> tuple[Variant | None, list[Variant]]:
    """Return ``(wild_type, mutants)`` for one gene directory.

    A variant directory with no .pdb file is skipped silently; the caller is
    expected to run qc_structures.py to see those.
    """
    found: list[tuple[Path, str, str]] = []   # (pdb, dirname, model sequence)
    for sub in sorted(p for p in gene_dir.iterdir() if p.is_dir()):
        pdbs = sorted(sub.glob("*.pdb"))
        if not pdbs:
            continue
        # Prefer AlphaFold's top-ranked model when several are present.
        pdb = next((p for p in pdbs if p.stem == "ranked_0"), pdbs[0])
        sequence, _ = extract_sequence(pdb)
        if not sequence:
            continue
        found.append((pdb, sub.name, sequence))

    # The wild-type sequence comes from the UniProt reference when there is one.
    # Mutation names are written in canonical numbering, so taking the sequence
    # from a model that is a different isoform -- or is simply missing a residue
    # -- shifts every position after the difference and applies the substitution
    # to the wrong residue. Two of the 37 wild-type models here do exactly that.
    ref = reference_for(gene_dir)
    wt: Variant | None = None
    for pdb, name, sequence in found:
        if name == WT_DIRNAME:
            wt = Variant(
                gene=gene_dir.name, name=name, pdb=pdb,
                sequence=ref[1] if ref else sequence,
                is_wt=True, model_sequence=sequence,
                derived=bool(ref), accession=ref[0] if ref else "",
            )
            break

    mutants: list[Variant] = []
    for pdb, name, sequence in found:
        if name == WT_DIRNAME:
            continue
        # Prefer wild type + the mutation in the name over this model's own
        # sequence; see the module docstring. Fall back to the model when there
        # is no wild type to build from, or the name does not describe a single
        # substitution -- qc_structures.py reports both cases.
        folded, derived = sequence, False
        if wt is not None:
            try:
                folded, derived = apply_mutation(wt.sequence, name), True
            except ValueError:
                pass
        mutants.append(Variant(
            gene=gene_dir.name, name=name, pdb=pdb, sequence=folded,
            is_wt=False, model_sequence=sequence, derived=derived,
            accession=wt.accession if wt else "",
        ))
    return wt, mutants


def load_ligands(gene_dir: Path) -> dict[str, str]:
    """Map drug name -> canonical SMILES for every .sdf at the top of *gene_dir*."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    ligands: dict[str, str] = {}
    for sdf in sorted(gene_dir.glob("*.sdf")):
        mol = next(Chem.ForwardSDMolSupplier(str(sdf)), None)
        if mol is None:
            continue
        ligands[sdf.stem] = Chem.MolToSmiles(mol)
    return ligands


def iter_gene_dirs(root: Path) -> list[Path]:
    return sorted(p for p in root.iterdir() if p.is_dir())


def iter_jobs(root: Path, genes: list[str] | None = None) -> list[Job]:
    """Enumerate every variant x ligand pair under *root*."""
    jobs: list[Job] = []
    for gene_dir in iter_gene_dirs(root):
        if genes and gene_dir.name not in genes:
            continue
        wt, mutants = load_variants(gene_dir)
        ligands = load_ligands(gene_dir)
        for variant in ([wt] if wt else []) + mutants:
            for drug, smiles in ligands.items():
                jobs.append(Job(variant=variant, drug=drug, smiles=smiles))
    return jobs


def parse_job_name(name: str) -> tuple[str, str, str]:
    """Inverse of ``Job.name``: ``GENE__VARIANT__DRUG`` -> the three fields."""
    parts = name.split(SEP)
    if len(parts) != 3:
        raise ValueError(f"cannot parse job name: {name!r}")
    return parts[0], parts[1], parts[2]
