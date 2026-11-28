#!/usr/bin/env ruby
# frozen_string_literal: true

# Re-records the transcription rows' ORACLE COLUMNS (aux, donotaddh,
# fixedh, recmet, snon, and the InChIKey hash extensions) — the
# companion to re-record-transcription.rb, which regenerated those
# rows' molfiles from their own SMILES and re-recorded only the
# identity fields. The other column-recording scripts
# (record-aux-info / record-donotaddh / record-modes-oracle /
# record-key-extensions) walk the whole corpus and have drifted from
# its current state, so this script re-records surgically: only the
# transcription rows' columns change, every other record stays
# byte-identical. Column recipes mirror the owning scripts exactly
# (the plain run's AuxInfo line; the -DoNotAddH pair; the
# -FixedH/-RecMet/-SNon pairs; the -XHash1/-XHash2 runs and the
# -MergeHash line).
#
#   ASCIICHEM_INCHI_BIN=inchi-1 ruby scripts/re-record-transcription-columns.rb

require 'json'
require 'tmpdir'

bin = ENV.fetch('ASCIICHEM_INCHI_BIN', 'inchi-1')
root = File.expand_path('..', __dir__)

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

MODES = {
  'fixedh' => ['-FixedH'],
  'recmet' => ['-RecMet'],
  'snon' => ['-SNon']
}.freeze

def run_oracle(bin, molfile, flags)
  Dir.mktmpdir do |dir|
    File.write(File.join(dir, 's.mol'), molfile)
    system(bin, File.join(dir, 's.mol'), File.join(dir, 'o.txt'),
           File.join(dir, 'o.log'), *flags, out: File::NULL, err: File::NULL)
    File.read(File.join(dir, 'o.txt'))
  end
end

def fields(txt)
  inchi = txt[/^InChI=\S+/]
  aux = txt[/^AuxInfo=\S+/]
  xhash1 = txt[/^XHash1=(\S+)/, 1]
  xhash2 = txt[/^XHash2=(\S+)/, 1]
  merged = txt[/^InChIHash=\S+/]
  { inchi: inchi, aux: aux, xhash1: xhash1, xhash2: xhash2, merged: merged }
end

ROWS.each do |file, ids|
  path = File.join(root, file)
  rows = JSON.parse(File.read(path))
  patched = 0
  rows.each do |rec|
    next unless ids.include?(rec['id'])

    molfile = rec.fetch('molfile')

    plain = fields(run_oracle(bin, molfile, ['-Key', '-XHash1', '-XHash2']))
    raise "#{rec['id']}: no plain identity" unless plain[:inchi] && plain[:aux]

    rec['aux'] = plain[:aux]
    rec['inchikey_xhash1'] = plain[:xhash1]
    rec['inchikey_xhash2'] = plain[:xhash2]

    merged = fields(run_oracle(bin, molfile, ['-Key', '-XHash1', '-XHash2', '-MergeHash']))
    raise "#{rec['id']}: no merged hash" unless merged[:merged]

    rec['inchikey_merged'] = merged[:merged]

    donotaddh = fields(run_oracle(bin, molfile, ['-Key', '-DoNotAddH']))
    raise "#{rec['id']}: no -DoNotAddH identity" unless donotaddh[:inchi]

    rec['donotaddh'] = { 'inchi' => donotaddh[:inchi], 'aux' => donotaddh[:aux] }

    MODES.each do |mode, flags|
      out = fields(run_oracle(bin, molfile, ['-Key', *flags]))
      raise "#{rec['id']}: no #{mode} identity" unless out[:inchi]

      rec[mode] = { 'inchi' => out[:inchi], 'aux' => out[:aux] }
    end

    patched += 1
  end
  raise "#{file}: expected #{ids.length} patched rows, got #{patched}" unless patched == ids.length

  File.write(path, "#{JSON.pretty_generate(rows)}\n")
  puts "#{file}: patched #{patched} rows"
end
