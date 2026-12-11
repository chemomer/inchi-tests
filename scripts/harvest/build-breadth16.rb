# Builds the breadth16 tranche: the multi-component triage rows that
# now record under the pooled-component molfiles and the /m /s layer
# conventions — every triage row the engine agrees on, skipping the
# rows already recorded in a tranche (their identifiers are in the
# corpus), each at triple agreement (gem ingest → oracle InChI and
# InChIKey = PubChem's).
#   ASCIICHEM_INCHI_BIN=… bundle exec ruby build-breadth16.rb TRIAGE.log BAD.txt CORPUS_DIR OUT.json
require "json"
require "net/http"
require "uri"
require "fileutils"
require "tmpdir"
require "asciichem"

triage_path = ARGV[0]
bad_path = ARGV[1]
corpus_dir = ARGV[2]
out_path = ARGV[3]

bad = JSON.parse(File.read(bad_path))
recorded_inchis = Dir[File.join(corpus_dir, "identity-breadth*.json")]
                  .flat_map { |path| JSON.parse(File.read(path)) }
                  .map { |row| row.fetch("inchi") }

rows = []
File.foreach(triage_path) do |line|
  match = line.match(/\A\{smiles: "((?:[^"\\]|\\.)*)", pubchem: "((?:[^"\\]|\\.)*)", oracle: "((?:[^"\\]|\\.)*)"\}/)
  next unless match

  decode = ->(s) { s.encode("UTF-8").gsub(/\\(.)/) { Regexp.last_match(1) } }
  rows << { smiles: decode.call(match[1]), pubchem_inchi: decode.call(match[2]) }
end

ORACLE = ENV.fetch("ASCIICHEM_INCHI_BIN", "inchi-1")
SCRATCH = Dir.mktmpdir("b16")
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

recorded_rows = []
skipped = { engine: bad.length, already: 0, unverified: 0 }
rows.each_with_index do |source, index|
  next if bad.include?(index)
  if recorded_inchis.include?(source[:pubchem_inchi])
    skipped[:already] += 1
    next
  end

  formula = AsciiChem.parse_smiles(source[:smiles])
  atoms = formula.nodes.flat_map { |molecule| AsciiChem::Structure::Graph.build!(molecule).first }
  tags = atoms.any? { |a| %w[S P].include?(a.element) } ? ["m3"] : []
  molfile = AsciiChem::Molfile.write(formula)
  oracle_inchi, oracle_key = oracle(molfile)
  unless oracle_inchi == source[:pubchem_inchi]
    skipped[:unverified] += 1
    next
  end
  key = pubchem_key(source[:pubchem_inchi])
  unless key.nil? || key == oracle_key
    skipped[:unverified] += 1
    next
  end
  recorded_rows << { "id" => "identity/breadth16-#{recorded_rows.length + 1}",
                     "structureClass" => "breadth", "tags" => tags,
                     "smiles" => source[:smiles], "molfile" => molfile,
                     "inchi" => oracle_inchi, "inchikey" => oracle_key }
  warn "ok   #{index} #{source[:smiles][0, 50]}"
end
File.write(out_path, JSON.pretty_generate(recorded_rows) + "\n")
warn "recorded #{recorded_rows.length}; skipped #{skipped.inspect}"
