# Harvest recipes — the breadth tranche builders

The per-tranche recording passes behind the corpus's `identity-breadth*.json`
fixtures. Each builder re-runs one tranche's harvest window end to end:
draw the candidate SMILES through the AsciiChem laid writer (Ruby gem),
derive the identifier with the oracle (`inchi-1`), look the InChIKey up
against PubChem, and record a fixture only at **triple agreement** — gem
ingest, oracle on the drawn molfile, and PubChem's record, InChIKey
included. Where PubChem serves no record, the key rides on the InChI
match (POST `/compound/inchi/property/InChI,InChIKey/JSON`; the path and
SMILES forms fail on radical/charged InChIs).

## Usage

```sh
ASCIICHEM_INCHI_BIN=/path/to/inchi-1 \
  bundle exec ruby scripts/harvest/build-breadth17.rb TRIAGE.log BAD.json CORPUS_DIR OUT.json
```

The arguments (per script; see its header comment):

1. the triage ledger lines to retry — one
   `{smiles: …, pubchem: …, oracle: …}` record per line (the importer's
   disagreement dump),
2. the candidate rows the importer could not record (`BAD.json`),
3. the corpus fixtures directory (the builder refuses to re-record an
   InChI already in any `identity-breadth*.json`),
4. the output fixture file for this tranche.

## The tranches

| script | tranche | what its pass adds |
|---|---|---|
| `build-breadth12.rb` | bracket-H / radical + deuterated rows | the gem's #244/#245 writer fixes unlocked the bracket-atom classes |
| `build-breadth14.rb` | the ring allene | first row over the cumulene axial-stereo engine leg |
| `build-breadth15.rb` | the macrocycle | the BOND_TAUTOM seeding leg |
| `build-breadth16.rb` | salts and solvates (78) | multi-component pooling at ingest; components ride the writer's pooled molfile |
| `build-breadth17.rb` | fused polycycles (43) | the **recording-time elkrb base**: the wedge reader reads over `Layout.layout(molecule).atoms` instead of the string-order synthesis positions (the variant lives only here — the gem's laid convention stays byte-stable) |
| `build-breadth18.rb` | multi-component /s rows (4) | recorded after the engine's multi-component /s collapse; retired from the triage ledger once the three assembly legs landed |

The CID 150000/7 windows ride the generalized importer directly (no
per-tranche builder): breadth19 (829) through the crossed-bond writer
(asciichem-ruby#252), breadth20 (13) through the pooled ligand-order
offsets (asciichem-ruby#254), and breadth21 (3) through the stereo
repair's bunched-arc rescue and zero-step skip (asciichem-ruby#257,
engine 1.1.18's crossed-non-stereogenic fix) — the window closes at
845 recorded, 0 triaged.

The generalized importer (`../import-pubchem-breadth-sdf.rb`) carries
the pooling and the elkrb second chance directly since inchi-tests#107;
these builders remain the per-tranche provenance of what was recorded
and why.

## Classifying the triage log

A harvest's disagreements land in its triage log
(`{smiles: "…", pubchem: "…", oracle: "…"}` lines). Before decoding
any of them, split the set with RDKit — the SMILES reference:

```sh
python3 scripts/harvest/classify-triage.py TRIAGE.log CORPUS_DIR
```

`ours` rows (RDKit derives PubChem's exact InChI; the gap is the
writer or the engine) are decode work. `upstream` rows are records
whose own SMILES contradicts their InChI — document the class, never
contact PubChem.

## Writer-change verification

A writer change is verified against the recorded drawings by re-deriving
every recorded identifier from the NEW writer's molfiles:

```sh
bundle exec ruby scripts/harvest/redraw-check.rb CORPUS_DIR identity-breadth11.json
```

It parses each fixture's `smiles`, draws it with the current writer,
derives through the oracle, and reports any row whose identifier moved.
The breadth11 tranche (3,764 rows) is the standing reference set — it
must stay 3,764/3,764 across writer refactors.
