#!/usr/bin/env ruby
# frozen_string_literal: true

# Records corpus/fixtures/rinchi-stereo-groups.json — the RInChI side
# of the stereo-groups law (chemomer#144's noted remainder): each
# stereo-groups probe molfile (the V3000 CFG + ABS/AND/OR collection
# forms recorded by record-stereo-groups-tranche.rb) composes as a
# self-reaction (the same molfile in both roles — the reaction identity
# is incidental; the point is the component carrying the collection
# blocks), and the RInChI oracle records the reaction's five lines. The
# recording ABORTS unless every grouped variant's RInChI equals its
# no-collection twin's — the collections are identity-inert on the
# reaction side too.
#
#   RINCHI_BIN=/path/to/rinchi_cmdline \
#     ruby scripts/record-rinchi-stereo-groups.rb \
#     > corpus/fixtures/rinchi-stereo-groups.json

require 'json'
require 'tmpdir'

rinchi_bin = ENV.fetch('RINCHI_BIN', 'rinchi_cmdline')
root = File.expand_path('..', __dir__)
probes = JSON.parse(File.read(File.join(root, 'corpus', 'fixtures', 'stereo-groups.json')))

def record_oracle(rinchi_bin, id, rxn, dir)
  path = File.join(dir, 'r.rxn')
  File.write(path, rxn)
  output = `#{rinchi_bin} #{path} 2>&1`
  lines = output.split("\n")
  rinchi = lines.find { |l| l.start_with?('RInChI=') }
  rauxinfo = lines.find { |l| l.start_with?('RAuxInfo=') }
  long_key = lines.find { |l| l.start_with?('Long-RInChIKey=') }
  short_key = lines.find { |l| l.start_with?('Short-RInChIKey=') }
  web_key = lines.find { |l| l.start_with?('Web-RInChIKey=') }
  raise "oracle produced no RInChI for #{id}:\n#{output}" unless rinchi && rauxinfo && short_key

  [rinchi, rauxinfo,
   short_key[/^Short-RInChIKey=(\S+)/, 1],
   long_key ? long_key[/=(\S+)$/, 1] : nil,
   web_key ? web_key[/=(\S+)$/, 1] : nil]
end

def write_rxn(id, molfile)
  out = +"$RXN\n#{id.split('/').last}\n  chemomer recording\n\n"
  out << format("%3d%3d\n", 1, 1)
  2.times do
    out << "$MOL\n"
    out << molfile
  end
  out
end

rows = []
recorded = {}
probes.each do |probe|
  id = probe['id'].split('/').last
  rxn = write_rxn(probe['id'], probe['molfile'])
  rinchi, rauxinfo, short_key, long_key, web_key =
    record_oracle(rinchi_bin, probe['id'], rxn, Dir.mktmpdir)
  recorded[id] = rinchi
  rows << {
    'id' => "rinchi-stereo-groups/#{id}",
    'rxnfile' => rxn,
    'rinchi' => rinchi,
    'rauxinfo' => rauxinfo,
    'shortKey' => short_key,
    'longKey' => long_key,
    'webKey' => web_key
  }
end

# The law, reaction side: every grouped variant's RInChI equals the
# no-collection twin's.
%w[abs and or].each do |kind|
  unless recorded["alanine-#{kind}"] == recorded['alanine-none']
    raise "reaction-side MDL_#{kind.upcase} conditioned the RInChI: " \
          "#{recorded["alanine-#{kind}"]} != #{recorded['alanine-none']}"
  end
end
%w[abs and or abs-or abs-single two-blocks].each do |kind|
  unless recorded["dichloro-#{kind}"] == recorded['dichloro-none']
    raise "reaction-side dichloro MDL_#{kind.upcase} conditioned the RInChI: " \
          "#{recorded["dichloro-#{kind}"]} != #{recorded['dichloro-none']}"
  end
end

puts JSON.pretty_generate(rows)
