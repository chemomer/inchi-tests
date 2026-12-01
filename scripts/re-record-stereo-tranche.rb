#!/usr/bin/env ruby
# frozen_string_literal: true

# Re-draws the stereo tranche's molfile bytes through the stereo
# construction writer (the truth-gated re-record): every chiral row's
# `molfile` regenerates from its own `smiles`, the 1.07.5 oracle reads
# the new bytes, and the row keeps its recorded `inchi` only when the
# drawn reading agrees — the triple law over the tranche. Rows whose
# drawn reading now agrees retire their writer-class triage debts; the
# script prints the retiring ids so the ledger edit is mechanical and
# audited.
#
#   RUBYLIB=<gem checkout>/lib ruby scripts/re-record-stereo-tranche.rb FIXTURE.json [FIXTURE...]
#
# The files rewrite in place; run from the corpus repo root.

require 'json'
require 'open3'
require 'tmpdir'
require 'asciichem'

ARGV.empty? and abort 'usage: re-record-stereo-tranche.rb FIXTURE.json [FIXTURE...]'

retired = []
disagreed = []
ARGV.each do |path|
  rows = JSON.parse(File.read(path))
  changed = 0
  rows.each do |row|
    smiles = row['smiles']
    next unless smiles && row['molfile']

    molecule = AsciiChem.parse_smiles(smiles).nodes.first
    drawn = AsciiChem::Molfile.write(molecule)
    next if drawn == row['molfile']

    Dir.mktmpdir do |dir|
      File.write(File.join(dir, 'one.mol'), drawn)
      _o, err, status = Open3.capture3('inchi-1', File.join(dir, 'one.mol'),
                                       File.join(dir, 'o.txt'), File::NULL,
                                       '-AuxNone', '-NoLabels', '-Key')
      raise "oracle failed on #{row['id']}: #{err}" unless status.success?

      reading = File.read(File.join(dir, 'o.txt'))[/^InChI=\S+/]
      if reading == row['inchi']
        row['molfile'] = drawn
        changed += 1
        retired << row['id']
      else
        disagreed << "#{row['id']}: drawn #{reading.split('/t').last} vs recorded #{row['inchi'].split('/t').last}"
      end
    end
  end
  File.write(path, JSON.pretty_generate(rows) + "\n") if changed.positive?
  warn "#{path}: #{changed} rows re-drawn"
end
warn "retired (drawn reading now agrees): #{retired.inspect}"
warn "still disagreeing: #{disagreed.inspect}" unless disagreed.empty?
