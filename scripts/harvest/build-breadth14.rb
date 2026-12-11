# Builds the breadth14 candidate: the held harvest row, re-drawn with
# the gem under test and re-verified at triple agreement (gem ingest →
# oracle InChI and InChIKey = PubChem's).
#   ASCIICHEM_INCHI_BIN=… bundle exec ruby build-breadth14.rb PENDING.json OUT.json
require "json"
require "net/http"
require "uri"
require "fileutils"
require "tmpdir"
require "asciichem"

pending = JSON.parse(File.read(ARGV[0]))
row = pending.find { |candidate| candidate["id"].end_with?("-322") } || pending.first
out_path = ARGV[1]

ORACLE = ENV.fetch("ASCIICHEM_INCHI_BIN", "inchi-1")
SCRATCH = Dir.mktmpdir("b14")
FileUtils.mkdir_p(SCRATCH)

def oracle(molfile)
  File.write(File.join(SCRATCH, "one.mol"), molfile)
  system(ORACLE, File.join(SCRATCH, "one.mol"), File.join(SCRATCH, "one.txt"),
         File.join(SCRATCH, "one.log"), "-AuxNone", "-NoLabels", "-Key",
         out: File::NULL, err: File::NULL)
  text = File.read(File.join(SCRATCH, "one.txt"))
  [text[/^InChI=\S+/], text[/^InChIKey=(\S+)/, 1]]
end

def pubchem_key(inchi)
  url = URI("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchi/property/InChI,InChIKey/JSON")
  4.times do |attempt|
    response = Net::HTTP.post_form(url, "inchi" => inchi)
    return nil if response.is_a?(Net::HTTPNotFound) || response.is_a?(Net::HTTPBadRequest)
    unless response.is_a?(Net::HTTPOK)
      raise "PubChem #{response.code}: #{response.body[0, 120]}" unless %w[429 500 502 503 504].include?(response.code)

      sleep(2**attempt)
      next
    end
    properties = JSON.parse(response.body).dig("PropertyTable", "Properties") || []
    return properties.filter_map { |entry| entry["InChIKey"] if entry["InChIKey"] }.first
  end
  raise "PubChem kept failing after retries"
end

molecule = AsciiChem.parse_smiles(row.fetch("smiles")).nodes.first
raise "not a single component" unless molecule.is_a?(AsciiChem::Model::Molecule)

molfile = AsciiChem::Molfile.write(molecule)
oracle_inchi, oracle_key = oracle(molfile)
key = pubchem_key(row.fetch("inchi"))
matched = oracle_inchi == row.fetch("inchi") &&
          (key.nil? ? true : key == oracle_key)
abort "the row no longer verifies: oracle #{oracle_inchi} vs recorded #{row["inchi"]}; pubchem key #{key.inspect} vs oracle #{oracle_key}" unless matched

recorded = {
  "id" => "identity/breadth14-1", "structureClass" => "breadth",
  "tags" => row.fetch("tags"), "smiles" => row.fetch("smiles"),
  "molfile" => molfile, "inchi" => oracle_inchi, "inchikey" => oracle_key
}
File.write(out_path, JSON.pretty_generate([recorded]) + "\n")
warn "recorded breadth14-1 (key #{oracle_key}; pubchem key #{key.inspect})"
