#!/usr/bin/env python3
"""Classify a harvest triage log against RDKit, the SMILES reference.

Every line of a triage log is a candidate the recording pipeline could
not match (`{smiles: "...", pubchem: "...", oracle: "..."}`). This
script asks RDKit for the InChI of the record's own SMILES and splits
the rows into:

  recorded          - already in the corpus (skip)
  rdkit-unparsable  - RDKit itself rejects the SMILES
  upstream          - RDKit derives a different InChI than PubChem's
                      record: the record is internally inconsistent
                      (never contact PubChem; note the class)
  ours              - RDKit derives PubChem's exact InChI: the gap is
                      the writer or the engine perception (the
                      decode work)

Requires RDKit (`pip install rdkit`) — run with a venv that has it:

  python3 scripts/harvest/classify-triage.py TRIAGE.log CORPUS_DIR

Prints one line per row and a class summary. Exit status is 0 always;
the classification is the output.
"""
import json
import re
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import inchi as rdinchi

RDLogger.DisableLog("rdApp.*")

LINE = re.compile(r'^\{smiles: "(.*)", pubchem: "(.*)", oracle: "(.*)"\}$')


def recorded_inchis(corpus_dir: Path) -> set:
    recorded = set()
    for path in corpus_dir.glob("identity-breadth*.json"):
        for row in json.loads(path.read_text()):
            recorded.add(row["inchi"])
    return recorded


def main() -> None:
    triage_path = Path(sys.argv[1])
    corpus_dir = Path(sys.argv[2])
    recorded = recorded_inchis(corpus_dir)

    classes: dict[str, list[str]] = {}
    for line in triage_path.read_text().splitlines():
        match = LINE.match(line.strip())
        if not match:
            continue
        smiles, pubchem, _oracle = match.groups()
        if pubchem in recorded:
            classes.setdefault("recorded", []).append(smiles)
            continue
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            classes.setdefault("rdkit-unparsable", []).append(smiles)
            continue
        rdkit_inchi = rdinchi.MolToInchi(molecule)
        if rdkit_inchi == pubchem:
            classes.setdefault("ours", []).append(smiles)
        else:
            classes.setdefault("upstream", []).append(smiles)

    for name, rows in sorted(classes.items()):
        print(f"== {name}: {len(rows)}")
        for smiles in rows:
            print(f"   {smiles}")


if __name__ == "__main__":
    main()
