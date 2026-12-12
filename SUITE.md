# The InChI suite

The conformance suite for InChI layer emission: an oracle corpus
recorded from the IUPAC reference implementation (`inchi-1`), the
fixture schema, the recording harness, and the gate contract every
engine must pass.

Single-contract rule, applied to InChI itself: **every engine — the
Ruby reference, the Rust port, any future language — passes the same
corpus, byte-for-byte, or it does not claim the layer.** The oracle
binary is a development-time test oracle only; this repo ships
identifier strings, never code from the InChI Trust.

## Corpus

`corpus/fixtures/` — one JSON array of fixtures per tranche
(`identity.json` seeds, `identity-breadth.json` the M0b breadth
sample, `identity-breadth2.json` the scaling tranche, the stereo and
E/Z tranches). One fixture per structure:

| Field | Meaning |
|---|---|
| `molfile` | Verbatim V2000 as fed to the oracle — the input engines derive from |
| `inchi` | The oracle's standard InChI (the ground truth) |
| `inchikey` | The oracle's standard InChIKey |
| `structureClass` | The coverage class the case exists for |

## Gate contract (current)

For every fixture, an engine emits every layer it claims and the
gate compares each emitted segment to the oracle's recording of that
layer kind, byte-for-byte — plus the native InChIKey against the
recorded key. The gate **compares every fixture and classifies the
result**; no measurement overrides exist:

- **pass** — every emitted segment matches and the key reproduces.
- **expected-failure skip** — the fixture is in `corpus/triage.json`
  with a dated, decoded reason. Triage entries are debts to retire,
  never settlements; a triaged fixture that passes again blocks CI
  (RETIREMENT) until its entry is withdrawn.
- **isotopic** — an `/i` layer (its own milestone).
- **beyond-±1** — an atom carries |charge| > 1, which the
  reference's GetAtomChargeType refuses to class (ATT_NONE; every
  charge-exchange quota skips it). The bound is PER-ATOM: totals are
  a plain signed sum and multi-onium/polyanion totals beyond ±1
  assemble normally (2026-10-31: the engines' gates track the
  per-atom bound; the last 29 total-bounded fixtures joined the
  compared set).

Layer rules the corpus pins (M1-era, still standing): Hill order
with the InChI twist; MDL H-count codes over the valence gap (C 4,
N 3, O 2, S 6, P 5, halogens/H 1; aromatic 1.5) with cations reading
the onium table instead (N/P 4, O/S/Se/Te 3 — an all-heavy sulfonium
or phosphonium carries no riding H, so its charge stays in `/q` with
no `/p`); ±1 proton
standardization (anion = neutral parent +1 H + `/p-1`, cation −1 H +
`/p+1`); isotopes invisible to the formula layer. Known open debt
classes live in triage.json — currently the ichitaut template
machinery over enolizable chemistry, a formula-H gap at charged
sites (the salt/charge port), and `/c` ordering ties over bridged
skeletons.

## Milestones (TODO.v2/16)

M1 formula layer → M2 `/c` connection layer → M3 `/h`, `/q`, `/p` →
M4 stereo → M5 InChIKey → bindings. The corpus grows with each
milestone: 1559 fixtures through the stereo/E/Z tranches (v0.2.5),
3559 with the breadth2 scaling tranche (v0.3.0), 5559 with the
breadth3 tranche (v0.3.1), 109,520 with the breadth4–8 SDF-batch
tranches (v0.3.52) — the ≥100k breadth target closed; 2,600 more
with the chiral breadth tranche (v0.3.64), 3,764 with its re-harvest
under the corrected laid writer (v0.3.65), 13 with the writer-fix
follow-up (v0.3.66), 1 with the engine's deuterium-token fix (v0.3.67),
1 with the allene axial stereo port (v0.3.68), 1 with the tautomer
deck's BOND_TAUTOM seeding (v0.3.69), 78 with the pooled-component
molfiles (v0.3.70), 43 with the recording-time elkrb base (v0.3.71)
and 4 with the engine's /s collapse (v0.3.72), 116,047 in all. The family gates fan out over
the cores (rayon in the consuming engines' CI).

## Recording

`scripts/record-identity-oracle.rb` regenerates the corpus from the
gem (molfile emission) + the oracle. Run it from an asciichem-ruby
checkout:

```sh
bundle exec ruby ../inchi-tests/scripts/record-identity-oracle.rb > ../inchi-tests/corpus/fixtures/identity.json
```

New coverage classes ride a corpus review, never a silent edit —
fixtures are never weakened to make an engine pass.

`scripts/import-pubchem-breadth-sdf.rb` records breadth tranches at
six-figure scale: PubChem CID windows → gem SMILES ingest → molfile →
one segmented Sdf run of the oracle, recording only the gem→oracle→
PubChem triple agreements (disagreements land in the tranche's triage
log — stereo-convention gaps surface there, see the gem's wedge
issue).

`scripts/record-stereo-tranche.rb` records the tetrahedral tranche
(gem-written wedges); `scripts/record-ez-tranche.rb` the E/Z tranche
(hand-laid layouts, /b presence asserted). The breadth importer
records only gem→oracle agreements; disagreements count in the run
log and surface as triage entries or bug fixes through the engines'
gates.

The chiral breadth tranche (`identity-breadth10.json`, 2,600
fixtures) is the importer's `LAID=1 STEREO=1` harvest: the spend
falls on stereo-marked PubChem sources, the gem draws each laid
molfile with its wedges, and a row records only when the gem's own
InChI, the oracle's reading of that drawing and PubChem's recorded
InChIKey agree — so every `/t`, `/b` and `?` in the tranche is a
hand the oracle read off a laid drawing. The harvest's gem-writer
triage (436 candidate rows where the oracle's reading of the gem's
drawing disagrees with PubChem — mostly hands the laid writer left
undefined) stays in the recording run's log; nothing triaged ships.

The re-harvest (`identity-breadth11.json`, 3,764 fixtures) runs the
same window again once the gem's laid writer reads its own drawings
(asciichem-ruby#239): the 2,600 rows return with corrected drawings
and 1,164 more record — the quaternary centres that used to draw as
their own mirror image, and the part of the window the first pass's
row cap never reached. 165 candidates triage and nothing triaged
ships in this tranche: 88 are salts and solvates the importer cannot
match by construction (it ingests a record's first component only); 34
differ
at a tetrahedral centre — 32 fused-polycycle drawings the reference
still cannot read under the string-order layout (two of them with a
wrong hand beside), 2 of the formula class below; 30 in the
double-bond layer — 17 PubChem records whose own InChI carries no
`/b` layer, 6 that mark a bond unknown, 4 drawn on the opposite side,
3 that differ otherwise; 11 formula rows where the gem grants bracket
atoms implicit hydrogens their brackets did not give (asciichem-ruby#243);
3 isotope rows where the gem writes more isotopes on one `M  ISO` line
than the reference reads (asciichem-ruby#242); 1 three-ligand centre
that starts its SMILES component, drawn as its mirror
(asciichem-ruby#241). Two triple-agreement rows are held back until
the engine reads them — chemomer#178 (allene axial stereo, the `?`
the reference lists at the cumulene centre) and chemomer#179 (the
macrocycle `C=N` bonds the reference removes as non-stereogenic) —
with their reproductions in the recording run's output.

The follow-up (`identity-breadth12.json`, 13 fixtures) records the
triage rows the gem's writer fixes made recordable (asciichem-ruby#244,
asciichem-ruby#245): the eleven bracket-hydrogen and radical rows —
a SMILES bracket atom now carries exactly the hydrogens its brackets
state, and the valence column carries them across the molfile — two of
the three deuterated rows, whose isotope layer the reference now reads
off a property block wrapped at the format's eight entries a line, and
the first-atom mirror row the mark rule fixes. The third deuterated
row followed once the engine's isotopic layer packed the D count onto
the atom's token the reference's way (chemomer#181, fixed by
chemomer#183; recorded as `identity-breadth13.json`), and the
ring-allene row once the engine treated an odd cumulene chain as a
stereocentre at its middle atom, undefined from a flat drawing
(chemomer#178, fixed by chemomer#185; recorded as
`identity-breadth14.json`), and the macrocycle row once the engine's
tautomer deck seeded BOND_TAUTOM over the detected groups — its
mark_alt deck had read ALTERN on the whole tautomer region where the
reference reads TAUTOM, making six C=N bonds candidates the reference
never had (chemomer#179, corrected on the issue; recorded as
`identity-breadth15.json`). The salts and solvates followed last,
once the molfile writer pooled a formula's dot components into one
file — the V2000 way to carry disconnected components, which let the
importer match a multi-component record's own InChI
(asciichem-ruby#248) — and the engine's /m and /s layers printed the
reference's component conventions (chemomer#189; recorded as
`identity-breadth16.json`, 78 fixtures, 74 of them multi-component).
The fused polycycles followed once the recording pipeline drew them on
the elkrb backend's own coordinates — the wedge reader reads whatever
base it is given, and the elkrb geometry de-crowds the string-order
axis's fused rings (`identity-breadth17.json`, 43 fixtures; the
variant base lives in the tranche builder, the gem's laid convention
stays byte-stable). The multi-component rows whose every layer but /s
matched were recorded on the engine's /s collapse (`identity-breadth18.json`,
4 fixtures) and ride no longer: the three legs they still needed landed
and the ledger is clear — identical components order by their stereo
parity bits (a class whose center differs from its first precedes the
same-handed class, the m1 twin precedes its m0 twin, the defined twin
precedes the stereo-free one), the isotope layer speaks every element's
standard mass (the reference's average-mass table — `99Tc` prints
`/i;;1+1`; Br's 80 and Se's 79 corrected on the way), and an isolated
positively charged hydrogen atom is a free proton (it leaves the
formula and rides `/p` — the Ti chelate's four print `/p+4`, a lone
one prints bare `/p+1`). The remaining 25 triage rows stay open as gem/engine
debt, NOT as upstream inconsistency: the RDKit cross-check derives
PubChem's exact InChI from PubChem's own SMILES for every one of
them — the records are internally consistent — so the gap is our
side: the laid writer over-assigns stereo (draws defined wedges and
sides for SMILES marks that do not transfer to the InChI, e.g. rings
whose direction marks do not close) and the engine's perception of
the crowded axis drawings diverges from the oracle on multi-component
macrolides. Both decodes are future work.

The over-assignment decode landed (2026-12-11, asciichem-ruby#252): the
dominant class was UNMARKED double bonds — the laid writer drew them
with real geometry and the oracle read a DEFINED `/b` the record never
had. An unmarked double bond now carries the crossed-bond code (V2000
stereo 3, "either"), and the class records: the CID 150000/7 window's
re-harvest went 800 → 829 recorded, 29 → 16 triaged (the elkrb second
chance's need fell 55 → 35 — the crossing fixed rows that used to need
it). The window records as `identity-breadth19.json` (829 fixtures,
the corpus at 116,876; the engine derives all 829 byte-for-byte). What
remains triaged in that window is the crowded-drawing `/t` class —
the multi-component macrolide perception decode, still open.

The macrolide half decoded a day later (2026-12-12, asciichem-ruby#254):
the "crowded" mirrors were the POOLED WRITER dropping each later
component's ring-closure reordering parity — `Atom#ligand_order` is
component-local while the pooled neighbors speak global indices, so
the delta lookup missed and the ring-closure centres drew mirrored.
Fixed, the same window re-harvested: **842 recorded** (was 829),
**3 triaged** (was 16) → `identity-breadth20.json` (13 fixtures, the
corpus at 116,889). Engine 1.1.16's stereo-CT ordering derives the
enantiomeric twins among them (breadth20-5/9 retired at the gate's
own demand); the ONE residual row (breadth20-13) rides the dated
triage ledger as the constitutional COMPONENT-ORDERING class — retired
2026-12-12 (inchi-tests#117) once the engine's comparator spoke
CompINChI2 faithfully (chemomer#202, released 1.1.17): the Hill
termination rule (an exhausted formula sorts last), heavy-atom
counts, the elements in canonical-rank order, and the connection
tables between them order the near-identical nucleotides by their
skeletons. The ledger is empty again; the corpus gates nothing
but derivable truth.

The final three rows of the CID 150000/7 window closed the same day
(2026-12-12): the gem writer's repair loop gained the 3-ligand
bunched-arc rescue (a centre whose ligands sit inside a narrow arc
beyond 200° swings a reserved ligand into the widest gap after the
length-ratio gate clears) and a zero-step skip (a candidate already at
its widest-gap midpoint advances to the next colliding neighbour
instead of spinning in place). The window re-harvests at **845
recorded, 0 triaged** → `identity-breadth21.json` (3 fixtures, the
corpus at 116,892, ledger empty; every row triple-verified against
oracle, PubChem InChI/InChIKey, and chemomer 1.1.18).

