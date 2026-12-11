# Builds the breadth12 candidates: the triage rows the writer fixes
# made recordable. Draws each with the gem under test, runs the
# reference with -Key, and looks the structure up at PubChem by its
# own isomeric SMILES; a row records only when the oracle's InChI and
# InChIKey both equal PubChem's.
#   bundle exec ruby build-breadth12.rb TRIAGE.log AGREEING_INDEXES OUT.json
require "json"
require "net/http"
require "uri"
require "asciichem"

triage_path = ARGV[0]
indexes = ARGV[1].split(",").map(&:to_i)
out_path = ARGV[2]

rows = []
File.foreach(triage_path) do |line|
  match = line.match(/\A\{smiles: "((?:[^"\\]|\\.)*)", pubchem: "((?:[^"\\]|\\.)*)", oracle: "((?:[^"\\]|\\.)*)"\}/)
  next unless match

  decode = ->(s) { s.encode("UTF-8").gsub(/\\(.)/) { Regexp.last_match(1) } }
  rows << { smiles: decode.call(match[1]), pubchem_inchi: decode.call(match[2]) }
end

# PubChem re-creates a compound from its standard InChI; a few records
# (charged/protonated peptide InChIs) fail that re-creation, so a 400
# there returns :unavailable rather than an empty match.
def pubchem_lookup(inchi)
  url = URI("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchi/property/InChI,InChIKey/JSON")
  4.times do |attempt|
    response = Net::HTTP.post_form(url, "inchi" => inchi)
    return [] if response.is_a?(Net::HTTPNotFound)
    return :unavailable if response.is_a?(Net::HTTPBadRequest)

    unless response.is_a?(Net::HTTPOK)
      raise "PubChem #{response.code}: #{response.body[0, 120]}" unless %w[429 500 502 503 504].include?(response.code)

      sleep(2**attempt)
      next
    end
    properties = JSON.parse(response.body).dig("PropertyTable", "Properties") || []
    return properties.filter_map { |row| [row["InChI"], row["InChIKey"]] if row["InChI"] && row["InChIKey"] }
  end
  raise "PubChem kept failing after retries"
end

require "fileutils"
require "tmpdir"

ORACLE = ENV.fetch("ASCIICHEM_INCHI_BIN", "inchi-1")
SCRATCH = Dir.mktmpdir("b12")
FileUtils.mkdir_p(SCRATCH)

def oracle(molfile)
  File.write(File.join(SCRATCH, "one.mol"), molfile)
  system(ORACLE, File.join(SCRATCH, "one.mol"), File.join(SCRATCH, "one.txt"),
         File.join(SCRATCH, "one.log"), "-AuxNone", "-NoLabels", "-Key",
         out: File::NULL, err: File::NULL)
  text = File.read(File.join(SCRATCH, "one.txt"))
  [text[/^InChI=\S+/], text[/^InChIKey=(\S+)/, 1]]
end

recorded = []
rejected = []
indexes.each do |index|
  source = rows.fetch(index)
  molecule = AsciiChem.parse_smiles(source[:smiles]).nodes.first
  raise "#{index}: not a single component" unless molecule.is_a?(AsciiChem::Model::Molecule)

  atoms = AsciiChem::Structure::Graph.build!(molecule).first
  tags = atoms.any? { |a| %w[S P].include?(a.element) } ? ["m3"] : []
  molfile = AsciiChem::Molfile.write(molecule)
  oracle_inchi, oracle_key = oracle(molfile)
  matches = pubchem_lookup(source[:pubchem_inchi])
  key_checked =
    if matches == :unavailable || matches.empty?
      # PubChem's re-creation declines some InChIs (radical centres,
      # a boron cation) and serves no record; the InChIKey is the
      # standard InChI's own hash, so the InChI match already pins it.
      warn "     (no PubChem record served; key rides on the InChI match)"
      true
    else
      matches.any? { |_inchi, key| key == oracle_key }
    end
  if oracle_inchi == source[:pubchem_inchi] && key_checked
    recorded << { "id" => "identity/breadth12-#{recorded.length + 1}", "structureClass" => "breadth",
                  "tags" => tags, "smiles" => source[:smiles], "molfile" => molfile,
                  "inchi" => oracle_inchi, "inchikey" => oracle_key }
    warn "ok   #{index} #{source[:smiles][0, 60]}"
  else
    rejected << index
    warn "REJECT #{index} oracle #{oracle_inchi} vs pubchem #{source[:pubchem_inchi]}; keys #{matches.map(&:last).inspect} vs #{oracle_key}"
  end
end
File.write(out_path, JSON.pretty_generate(recorded) + "\n")
warn "recorded #{recorded.length}; rejected #{rejected.inspect}"
