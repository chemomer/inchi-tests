#!/usr/bin/env ruby
# frozen_string_literal: true

# Re-records the transcription-disagreement rows from their own SMILES
# (chemomer#144's follow-up sweep): fifteen fixture molfiles carried a
# systemic transcription error — every S=O double after the first was
# spelled single, so the drawings drew S with valence 5, the oracle
# added a proton, and the recorded H4O4S identities faithfully
# recorded the broken drawings while the rows' own SMILES spelled the
# true species. The fix is the recording discipline itself: each
# affected row's molfile regenerates from its SMILES through the
# reference gem (the family's molfile field is the gem writer's
# emission by definition) and the oracle re-records the identity.
#
#   ASCIICHEM_INCHI_BIN=inchi-1 ruby scripts/re-record-transcription.rb
#     (from an asciichem-ruby checkout: the gem is the reference)
#
# Surgical: only the listed rows' molfile + identity fields change;
# every other record — the coordinate-re-recorded E/Z rows included —
# stays byte-identical. The engine legs (chemomer's smiles gate, the
# rs identity gate) drop their skips in the repos that own them; the
# gates are the agreement proof.

require 'asciichem'
require 'json'
require 'tmpdir'

# The gem's molfile writer is single-fragment, so each dot component
# emits its own V2000 and the fragments merge (the multicomponent
# tranche's recording convention, record-multicomponent-tranche.rb).
def molfile_for(parsed)
  parts = parsed.nodes.map { |node| AsciiChem::Molfile.write(node) }
  raise 'no components' if parts.empty?

  return parts.first if parts.length == 1

  atoms = []
  bonds = []
  mlines = []
  parts.each do |txt|
    lines = txt.split("\n")
    na = lines[3][0, 3].to_i
    nb = lines[3][3, 3].to_i
    base = atoms.length
    atoms.concat(lines[4, na])
    nb.times do |i|
      b = lines[4 + na + i]
      bonds << format('%3d%3d%3d', b[0, 3].to_i + base, b[3, 3].to_i + base, b[6, 3].to_i)
    end
    lines[(4 + na + nb)..].each do |l|
      next if l.strip.empty? || l.start_with?('M  END')

      mlines << l
    end
  end
  out = +"merged\n  AsciiChem\n\n"
  out += format("%3d%3d  0  0  0  0  0  0  0  0999 V2000\n", atoms.length, bonds.length)
  out << atoms.join("\n") << "\n"
  bonds.each { |b| out << b << "\n" }
  mlines.each { |l| out << l << "\n" }
  out << "M  END\n"
  out
end

bin = ENV.fetch('ASCIICHEM_INCHI_BIN', 'inchi-1')
root = File.expand_path('..', __dir__)

# The transcription-disagreement ids (chemomer smiles_gate's list) and
# the fixture files carrying them.
ROWS = {
  'corpus/fixtures/identity.json' => [
    'identity/sulfuric-acid',
    'identity/sulfate-2'
  ],
  'corpus/fixtures/identity-multicomponent.json' => [
    'identity/multi-sodium-hydrogen-sulfate',
    'identity/multi-magnesium-sulfate',
    'identity/multi-calcium-sulfate',
    'identity/multi-copper-sulfate',
    'identity/multi-sodium-thiosulfate',
    'identity/multi-potassium-permanganate',
    'identity/multi-sodium-dodecyl-sulfate',
    'identity/multi-ammonium-sulfate',
    'identity/multi-sodium-citrate',
    'identity/multi-magnesium-sulfate-heptahydrate',
    'identity/multi-copper-sulfate-pentahydrate',
    'identity/multi-alum-dodecahydrate',
    'identity/multi-sodium-sulfate-decahydrate'
  ]
}.freeze

def run_oracle(bin, molfile)
  Dir.mktmpdir do |dir|
    File.write(File.join(dir, 's.mol'), molfile)
    system(bin, File.join(dir, 's.mol'), File.join(dir, 'o.txt'),
           File.join(dir, 'o.log'), '-AuxNone', '-NoLabels', '-Key',
           out: File::NULL, err: File::NULL)
    txt = File.read(File.join(dir, 'o.txt'))
    [txt[/^InChI=\S+/], txt[/^InChIKey=(\S+)/, 1]]
  end
end

ROWS.each do |file, ids|
  path = File.join(root, file)
  rows = JSON.parse(File.read(path))
  patched = 0
  rows.each do |rec|
    next unless ids.include?(rec['id'])

    smiles = rec.fetch('smiles')
    molfile = molfile_for(AsciiChem.parse_smiles(smiles))
    inchi, key = run_oracle(bin, molfile)
    raise "#{rec['id']}: the oracle produced no identity" unless inchi && key

    rec['molfile'] = molfile
    rec['inchi'] = inchi
    rec['inchikey'] = key
    patched += 1
  end
  raise "#{file}: expected #{ids.length} patched rows, got #{patched}" unless patched == ids.length

  File.write(path, "#{JSON.pretty_generate(rows)}\n")
  puts "#{file}: patched #{patched} rows"
end
