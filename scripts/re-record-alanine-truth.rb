#!/usr/bin/env ruby
# frozen_string_literal: true

# Re-records the two alanine identity rows from the stereo
# construction's drawn bytes (chemomer#159's corpus train): the
# recorded strings were the ENANTIOMERS — the gem writer's flat
# first-bond rule drew the opposite hand, and the oracle faithfully
# recorded the drawn molecule's identity under the row's label. The
# construction writer draws the truth, so the full row block
# (identity, key, key extensions, aux, every option mode)
# regenerates from the new bytes. The row's SMILES and label never
# change — they were right all along.
#
#   RUBYLIB=<gem checkout>/lib ruby scripts/re-record-alanine-truth.rb
#
# Surgical: only the two rows change. The script raises unless the
# drawn reading flips each row's recorded string exactly as the
# #159 analysis predicts (the labels' own identities).

require 'json'
require 'tmpdir'
require 'asciichem'

bin = ENV.fetch('ASCIICHEM_INCHI_BIN', 'inchi-1')
path = File.expand_path('../corpus/fixtures/identity.json', __dir__)

# The row labels and their SMILES are the truth anchors: the drawn
# reading must equal PubChem's identity for the labelled compound.
# L-alanine (CID 5950): t2-/m0/s1; D-alanine (CID 71080): t2-/m1/s1.
TRUTH = {
  'identity/l-alanine' => 'InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1',
  'identity/d-alanine' => 'InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m1/s1'
}.freeze

def run_oracle(bin, molfile, flags)
  Dir.mktmpdir do |dir|
    File.write(File.join(dir, 's.mol'), molfile)
    system(bin, File.join(dir, 's.mol'), File.join(dir, 'o.txt'), *flags,
           out: File::NULL, err: File::NULL)
    File.read(File.join(dir, 'o.txt'))
  end
end

rows = JSON.parse(File.read(path))
patched = 0
MODES = {
  'fixedh' => ['-FixedH'],
  'recmet' => ['-RecMet'],
  'snon' => ['-SNon']
}.freeze
rows.each do |rec|
  truth = TRUTH[rec['id']]
  next unless truth

  molecule = AsciiChem.parse_smiles(rec['smiles']).nodes.first
  molfile = AsciiChem::Molfile.write(molecule)

  std = run_oracle(bin, molfile, ['-AuxNone', '-NoLabels', '-Key'])
  inchi = std[/^InChI=\S+/]
  key = std[/^InChIKey=(\S+)/, 1]
  raise "no standard InChI for #{rec['id']}" unless inchi && key
  raise "#{rec['id']}: the drawn reading #{inchi} is not the labelled truth #{truth}" unless inchi == truth

  plain = run_oracle(bin, molfile, ['-Key', '-XHash1', '-XHash2'])
  xhash1 = plain[/^XHash1=(\S+)/, 1]
  xhash2 = plain[/^XHash2=(\S+)/, 1]
  merged = run_oracle(bin, molfile, ['-Key', '-XHash1', '-XHash2', '-MergeHash'])
  merged_line = merged[/^InChIHash=(\S+)/, 1]
  raise "no key extensions for #{rec['id']}" unless xhash1 && xhash2 && merged_line
  raise "merged hash mismatch for #{rec['id']}" unless merged_line == "#{key}-#{xhash1}-#{xhash2}"

  aux = run_oracle(bin, molfile, [])[/^AuxInfo=\S+/]
  raise "no aux for #{rec['id']}" unless aux

  rec['molfile'] = molfile
  rec['inchi'] = inchi
  rec['inchikey'] = key
  rec['aux'] = aux
  rec['inchikey_xhash1'] = xhash1
  rec['inchikey_xhash2'] = xhash2
  rec['inchikey_merged'] = "InChIHash=#{merged_line}"

  MODES.each do |mode, flags|
    txt = run_oracle(bin, molfile, flags)
    lines = txt.scan(/^InChI=\S+/)
    mode_aux = txt[/^AuxInfo=\S+/]
    raise "no #{mode} output for #{rec['id']}" if lines.empty? || mode_aux.nil?

    rec[mode] = { 'inchi' => lines.length == 1 ? lines[0] : lines, 'aux' => mode_aux }
  end

  dna = run_oracle(bin, molfile, ['-Key', '-DoNotAddH'])
  dna_inchi = dna[/^InChI=\S+/]
  dna_aux = dna[/^AuxInfo=\S+/]
  raise "no DoNotAddH output for #{rec['id']}" unless dna_inchi && dna_aux

  rec['donotaddh'] = { 'inchi' => dna_inchi, 'aux' => dna_aux }
  patched += 1
end

raise "expected to patch 2 rows, patched #{patched}" unless patched == 2

File.write(path, JSON.pretty_generate(rows))
puts "patched #{patched} rows"
