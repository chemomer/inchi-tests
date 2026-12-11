#!/usr/bin/env ruby
# frozen_string_literal: true

# Re-derives a recorded tranche through the CURRENT writer: every
# fixture's smiles is parsed and drawn with the gem's laid molfile
# writer, the identifier comes from the oracle, and any row whose
# identifier moved off the recording is reported. The standing
# reference set is identity-breadth11.json (3,764 rows) — a writer
# refactor is clean when it stays 3,764/3,764.
#
#   ASCIICHEM_INCHI_BIN=/path/to/inchi-1 \
#     bundle exec ruby scripts/harvest/redraw-check.rb CORPUS_DIR identity-breadth11.json
require 'json'
require 'tmpdir'
require 'asciichem'

corpus_dir = ARGV.fetch(0)
fixture = ARGV.fetch(1)
inchi_bin = ENV.fetch('ASCIICHEM_INCHI_BIN', '/opt/homebrew/bin/inchi-1')

rows = JSON.parse(File.read(File.join(corpus_dir, fixture)))
abort "no rows in #{fixture}" if rows.empty?

moved = []
unreadable = 0
Dir.mktmpdir do |dir|
  rows.each do |row|
    molecule = AsciiChem.parse_smiles(row.fetch('smiles')).nodes.first
    written = AsciiChem::Molfile.write(molecule, layout: true)
    mol_path = File.join(dir, 'row.mol')
    File.write(mol_path, written)
    system(inchi_bin, mol_path, File.join(dir, 'row.txt'), File.join(dir, 'row.log'),
           '-AuxNone', '-NoLabels', out: File::NULL, err: File::NULL)
    derived = File.read(File.join(dir, 'row.txt'))[/^InChI=\S+/]
    if derived.nil?
      unreadable += 1
      moved << row.fetch('id')
    elsif derived != row.fetch('inchi')
      moved << row.fetch('id')
    end
  rescue StandardError
    unreadable += 1
    moved << row.fetch('id')
  end
end

total = rows.length
puts "#{total - moved.length}/#{total} reproduce; #{unreadable} unreadable"
unless moved.empty?
  puts 'moved rows:'
  moved.each { |id| puts "  #{id}" }
end
exit moved.empty? ? 0 : 1
