#!/usr/bin/env ruby
# frozen_string_literal: true

# Records corpus/fixtures/stereo-groups.json — the V3000 enhanced-
# stereochemistry tranche (chemomer#144: ABS/AND/OR collection lines).
# The probes pin, over the IUPAC oracle 1.07.5, what the standard
# identity layers actually do with grouped stereocentres: CFG wedge
# codes carry the tetrahedral layer and the COLLECTION blocks are
# identity-inert — every grouped variant must derive the SAME InChI as
# its no-collection twin, and the recording ABORTS otherwise (a future
# oracle that starts conditioning identity on groups is caught here,
# not in an engine release). Development-time only: the corpus ships
# the recorded strings, never the oracle.
#
#   ASCIICHEM_INCHI_BIN=/path/to/inchi-1 \
#     ruby scripts/record-stereo-groups-tranche.rb > corpus/fixtures/stereo-groups.json

require 'json'
require 'open3'
require 'tmpdir'

bin = ENV.fetch('ASCIICHEM_INCHI_BIN', 'inchi-1')
root = File.expand_path('..', __dir__)
fixtures_dir = File.join(root, 'corpus', 'fixtures')

# The alanine scaffold: the identity corpus's own l-alanine encoding
# converted to V3000 (CFG=3 on the N→C* bond, the hash wedge's V3000
# form) — its no-collection twin must equal the recorded V2000 row
# identity/l-alanine byte-for-byte in the /t /m layers.
ALANINE = <<~MOL
  alanine
    AsciiChem

    0  0  0  0  0  0  0  0  0  0999 V3000
  M  V30 BEGIN CTAB
  M  V30 COUNTS 6 5 0 0 0
  M  V30 BEGIN ATOM
  M  V30 1 N 0 0 0 0
  M  V30 2 C 1 1 0 0
  M  V30 3 C 2 1 0 0
  M  V30 4 C 1 0 0 0
  M  V30 5 O 2 0 0 0
  M  V30 6 O -1 1 0 0
  M  V30 END ATOM
  M  V30 BEGIN BOND
  M  V30 1 1 2 1 CFG=3
  M  V30 2 1 2 3
  M  V30 3 1 2 4
  M  V30 4 2 4 5
  M  V30 5 1 4 6
  M  V30 END BOND
  @@COLLECTION@@M  V30 END CTAB
  M  END
MOL

# The 2,3-dichlorobutane scaffold: two genuine stereocentres (C2, C3),
# each with an up-wedge (CFG=1) off its terminal bond.
DICHLORO = <<~MOL
  dichlorobutane
    AsciiChem

    0  0  0  0  0  0  0  0  0  0999 V3000
  M  V30 BEGIN CTAB
  M  V30 COUNTS 6 5 0 0 0
  M  V30 BEGIN ATOM
  M  V30 1 C 0 0 0 0
  M  V30 2 C 1 1 0 0
  M  V30 3 C 1 1 0 0
  M  V30 4 C 0 0 0 0
  M  V30 5 Cl 0 0 0 0
  M  V30 6 Cl 0 0 0 0
  M  V30 END ATOM
  M  V30 BEGIN BOND
  M  V30 1 1 1 2
  M  V30 2 1 2 3
  M  V30 3 1 3 4 CFG=1
  M  V30 4 1 2 5 CFG=1
  M  V30 5 1 3 6
  M  V30 END BOND
  @@COLLECTION@@M  V30 END CTAB
  M  END
MOL

PROBES = [
  # The baseline: no collection at all — the wedge-only behaviour the
  # collections must not disturb.
  ['alanine-none', ALANINE, ''],
  ['dichloro-none', DICHLORO, ''],
  # Single centre, one group per kind.
  ['alanine-abs', ALANINE, "M  V30 BEGIN COLLECTION\nM  V30 MDL_ABS 2\nM  V30 END COLLECTION\n"],
  ['alanine-and', ALANINE, "M  V30 BEGIN COLLECTION\nM  V30 MDL_AND 2\nM  V30 END COLLECTION\n"],
  ['alanine-or', ALANINE, "M  V30 BEGIN COLLECTION\nM  V30 MDL_OR 2\nM  V30 END COLLECTION\n"],
  # Two centres, one group per kind over both.
  ['dichloro-abs', DICHLORO, "M  V30 BEGIN COLLECTION\nM  V30 MDL_ABS 2 3\nM  V30 END COLLECTION\n"],
  ['dichloro-and', DICHLORO, "M  V30 BEGIN COLLECTION\nM  V30 MDL_AND 2 3\nM  V30 END COLLECTION\n"],
  ['dichloro-or', DICHLORO, "M  V30 BEGIN COLLECTION\nM  V30 MDL_OR 2 3\nM  V30 END COLLECTION\n"],
  # Split groups: the two centres in different kinds (mixed-group file).
  ['dichloro-abs-or', DICHLORO,
   "M  V30 BEGIN COLLECTION\nM  V30 MDL_ABS 2\nM  V30 MDL_OR 3\nM  V30 END COLLECTION\n"],
  # One centre grouped, the other ungrouped (grouped + non-grouped mix).
  ['dichloro-abs-single', DICHLORO,
   "M  V30 BEGIN COLLECTION\nM  V30 MDL_ABS 2\nM  V30 END COLLECTION\n"],
  # Multiple collections in one file.
  ['dichloro-two-blocks', DICHLORO,
   "M  V30 BEGIN COLLECTION\nM  V30 MDL_ABS 2\nM  V30 END COLLECTION\n" \
   "M  V30 BEGIN COLLECTION\nM  V30 MDL_AND 3\nM  V30 END COLLECTION\n"],
  # An empty group (no member atoms): the oracle's acceptance pins the
  # degenerate block's handling.
  ['alanine-empty-group', ALANINE,
   "M  V30 BEGIN COLLECTION\nM  V30 MDL_ABS\nM  V30 END COLLECTION\n"]
].freeze

def oracle_record(bin, molfile)
  Dir.mktmpdir do |dir|
    File.write(File.join(dir, 's.mol'), molfile)
    _out, err, status = Open3.capture3(bin, File.join(dir, 's.mol'),
                                       File.join(dir, 'o.txt'),
                                       File.join(dir, 'o.log'),
                                       '-AuxNone', '-NoLabels', '-Key')
    txt = File.read(File.join(dir, 'o.txt'))
    inchi = txt[/^InChI=\S+/]
    key = txt[/^InChIKey=(\S+)/, 1]
    raise "oracle produced no InChI:\n#{txt}#{err}status #{status}" unless inchi && key

    [inchi, key]
  end
end

# The V2000 twin of the alanine scaffold (identity-stereo.json's
# identity/l-alanine recording): the no-collection V3000 twin must
# carry the same stereo layers.
v2000 = JSON.parse(File.read(File.join(fixtures_dir, 'identity-stereo.json')))
  .find { |row| row['id'] == 'identity/l-alanine' }
raise 'identity/l-alanine missing from identity-stereo.json' unless v2000

rows = []
recorded = {}

PROBES.each do |(id, scaffold, collection)|
  molfile = scaffold.sub('@@COLLECTION@@', collection)
  inchi, key = oracle_record(bin, molfile)
  recorded[id] = inchi
  rows << {
    'id' => "stereo-groups/#{id}",
    'structureClass' => 'v3000-stereo-groups',
    'molfile' => molfile,
    'inchi' => inchi,
    'inchikey' => key
  }
end

# The pinned law: collections are identity-inert. Every grouped
# variant equals its no-collection twin, and the no-collection alanine
# twin equals the recorded V2000 row.
%w[abs and or].each do |kind|
  unless recorded["alanine-#{kind}"] == recorded['alanine-none']
    raise "MDL_#{kind.upcase} conditioned the identity: " \
          "#{recorded["alanine-#{kind}"]} != #{recorded['alanine-none']}"
  end
end
unless recorded['alanine-none'] == v2000['inchi']
  raise "the V3000 twin disagrees with the recorded V2000 row: " \
        "#{recorded['alanine-none']} != #{v2000['inchi']}"
end
%w[abs and or abs-or abs-single two-blocks].each do |kind|
  unless recorded["dichloro-#{kind}"] == recorded['dichloro-none']
    raise "dichloro MDL_#{kind.upcase} conditioned the identity: " \
          "#{recorded["dichloro-#{kind}"]} != #{recorded['dichloro-none']}"
  end
end

puts JSON.pretty_generate(rows)
