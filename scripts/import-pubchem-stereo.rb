#!/usr/bin/env ruby
# frozen_string_literal: true

# Builds corpus/fixtures/identity-pubchem-stereo.json from the
# PubChem-anchored triples (cid, SMILES, InChI, InChIKey — PubChem's
# own self-consistent records): the gem draws each SMILES to a molfile,
# the 1.07.5 oracle reads those bytes, and the row records the PubChem
# identity only when the drawn reading agrees — the triple-agreement
# law over the stereo tranche the corpus never had (the #233-wedge
# finding: the stereo recordings were self-referential). Rows whose
# drawn reading disagrees with PubChem are listed on stdout as
# writer-class debts (the joint-rule wave's scope), still recorded
# with the PubChem truth as the row's inchi so the reader gate can
# carry them through the triage ledger.
#
#   ruby scripts/import-pubchem-stereo.rb ANCHORS.tsv OUT.json

require 'json'
require 'net/http'
require 'open3'
require 'tmpdir'
require 'asciichem'

# The anchors file carries cid\tSMILES\tInChI; the InChIKeys come
# from PubChem's property API (one batch for the whole set).
def fetch_keys(cids)
  url = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid' \
        "/#{cids.join(',')}/property/InChIKey/JSON"
  body = Net::HTTP.get(URI(url))
  JSON.parse(body).dig('PropertyTable', 'Properties')
      .filter_map { |row| [row['CID'].to_s, row['InChIKey']] }.to_h
end

anchors_path = ARGV[0] or abort 'usage: import-pubchem-stereo.rb ANCHORS.tsv OUT.json'
out_path = ARGV[1] or abort 'usage: import-pubchem-stereo.rb ANCHORS.tsv OUT.json'

triples = File.readlines(anchors_path).filter_map do |line|
  fields = line.strip.split("\t")
  next nil unless fields.length >= 3

  [fields[0], fields[1], fields[2]]
end
keys = fetch_keys(triples.map(&:first))

rows = []
debts = []
triples.each do |cid, smiles, inchi|
  key = keys.fetch(cid) { abort "no PubChem key for cid #{cid}" }
  molecule = AsciiChem.parse_smiles(smiles).nodes.first
  molfile = AsciiChem::Molfile.write(molecule)
  Dir.mktmpdir do |dir|
    src = File.join(dir, 'one.mol')
    File.write(src, molfile)
    out = File.join(dir, 'o.txt')
    _o, err, status = Open3.capture3('inchi-1', src, out, File::NULL,
                                     '-AuxNone', '-NoLabels', '-Key')
    raise "oracle failed on cid #{cid}: #{err}" unless status.success?

    reading = File.read(out)
    oracle_inchi = reading[/^InChI=\S+/]
    agrees = oracle_inchi == inchi
    puts "cid #{cid}: #{agrees ? 'agrees' : "DISAGREES drawn=#{oracle_inchi}"}"
    debts << cid unless agrees
    rows << { 'id' => "identity/pubchem-stereo/#{rows.length + 1}",
              'structureClass' => 'stereo-tetrahedral', 'tags' => [],
              'cid' => cid.to_i, 'smiles' => smiles, 'molfile' => molfile,
              'inchi' => inchi, 'inchikey' => key }
  end
end

warn "rows: #{rows.length}, drawn-reading debts: #{debts.inspect}"
File.write(out_path, JSON.pretty_generate(rows) + "\n")
