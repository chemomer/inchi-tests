#!/usr/bin/env ruby
# frozen_string_literal: true

# The breadth importer's SDF-batch form (the same triple-agreement law
# as import-pubchem-breadth.rb — gem SMILES ingest → molfile → the
# IUPAC oracle must reproduce PubChem's own recorded InChI and
# InChIKey — and the same row shape), with the oracle work batched:
# the candidates' molfiles ride ONE Sdf through a single oracle run
# instead of one subprocess per structure, so six-figure tranches
# record in minutes rather than hours. Each Sdf record carries its CID
# in a data field, so the oracle's per-record blocks rematch by CID
# regardless of how the run orders or drops them.
#
#   ruby scripts/import-pubchem-breadth-sdf.rb START STEP CANDIDATES LIMIT OUT.json [TRIAGE.log] [PREFIX]
#
# Two environment switches serve the chiral harvest — the tranche the
# unlaid importer could never record (a zero-coordinate molfile carries
# no hand for the oracle to read, so every stereo row disagreed and
# landed in the triage log):
#
#   LAID=1    the gem writes laid molfiles (layout: true — the stereo
#             construction draws each centre's geometry), so the
#             oracle reads the /t and /b layers;
#   STEREO=1  only stereo-marked sources are ingested (SMILES carrying
#             @, / or \) — the harvest spends its candidates on the
#             rows the unlaid tranches dropped.

require 'net/http'
require 'json'
require 'tmpdir'
require 'asciichem'

# The elkrb-base second-chance draw: the stereo wedge reader reads
# over the elkrb backend's own coordinates instead of the string-order
# stereo construction — the fused-polycycle second chance (the
# recordings' identity-breadth17). The recording pipeline arbitrates
# it through the oracle; the gem's laid convention stays byte-stable.
class ElkrbBaseWriter < AsciiChem::Molfile::Writer
  private

  def synthesize_stereo(atoms, edges)
    super(atoms, edges)
    nodes = @molecule.is_a?(AsciiChem::Model::Formula) ? @molecule.nodes.grep(AsciiChem::Model::Molecule) : [@molecule]
    positions = []
    offset_x = 0.0
    nodes.each do |molecule|
      laid = AsciiChem::Layout.layout(molecule).atoms
      next if laid.empty?

      positions.concat(laid.map { |atom| [atom.x + offset_x, atom.y] })
      offset_x += laid.map(&:x).max + 1.5
    end
    positions.concat(Array.new(atoms.length - positions.length, [0.0, 0.0]))
    @synthesis_positions = positions
  end
end

start_cid = ARGV[0].to_i
step = ARGV[1].to_i
candidates = ARGV[2].to_i
limit = ARGV[3].to_i
out_path = ARGV[4] or abort "usage: import-pubchem-breadth-sdf.rb START STEP CANDIDATES LIMIT OUT.json [TRIAGE.log] [PREFIX]"
triage_path = ARGV[5] == '-' ? nil : ARGV[5]
prefix = ARGV[6] || 'breadth'

cids = (0...candidates).map { |i| start_cid + i * step }
base = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid'
organic = /\A(C|H|B|N|O|F|Si|P|S|Cl|Br|I)+\z/

require 'uri'

def fetch(url)
  uri = URI(url)
  # Rate-limit and transient server answers retry with backoff; a
  # hard error (a malformed batch, a network refusal) still raises.
  4.times do |attempt|
    response = Net::HTTP.get_response(uri)
    return response.body if response.is_a?(Net::HTTPOK)
    raise "PubChem #{response.code}: #{response.body[0, 200]}" unless %w[429 500 502 503 504].include?(response.code)

    sleep(2**attempt)
  end
  raise "PubChem kept answering #{Net::HTTP.get_response(uri).code} after retries: #{url}"
end

# Multi-property output requires JSON (TXT is single-property).
def fetch_triples(batch, base)
  body = fetch("#{base}/#{batch.join(',')}/property/IsomericSMILES,InChI,InChIKey/JSON")
  properties = JSON.parse(body).dig('PropertyTable', 'Properties') || []
  properties.filter_map do |row|
    # PubChem answers with the SMILES key when a compound carries no
    # stereo; accept both spellings.
    smiles = row['IsomericSMILES'] || row['SMILES']
    next nil unless smiles && row['InChI'] && row['InChIKey']

    [row['CID'].to_s, smiles, row['InChI'], row['InChIKey']]
  end
rescue JSON::ParserError => e
  warn "batch parse failed: #{e.message}"
  []
end

triples = {}
cids.each_slice(100).with_index do |batch, batch_index|
  fetch_triples(batch, base).each do |cid, smiles, inchi, key|
    triples[cid] = [smiles, inchi, key]
  end
  warn "batch #{batch_index}: #{triples.length} structures so far" if (batch_index % 100).zero?
  sleep 0.3
end
warn "candidate structures: #{triples.length}"

# Phase 2: gem ingest, organic filter, molfile emission — the
# ingestion is in-memory; the oracle reads the Sdf.
laid = ENV.key?('LAID')
stereo_only = ENV.key?('STEREO')
stereo_marked = /[@\/\\]/
ingested = {} # cid => [smiles, molfile, tags]
ingested_nodes = {} # cid => the model node (Molecule or pooled Formula)
skips = { parse: 0, elements: 0 }
triples.each do |cid, (smiles, _pubchem_inchi, _pubchem_key)|
  break if ingested.length >= limit * 5

  next if stereo_only && !stereo_marked.match?(smiles)

  # A multi-component record pools its dot components into one
  # molfile (the V2000 way to carry disconnected components) so the
  # identifier can match the record's own multi-component InChI; a
  # single-component record writes its molecule as before.
  formula = begin
    AsciiChem.parse_smiles(smiles)
  rescue AsciiChem::Error
    skips[:parse] += 1
    next
  end
  components = formula.nodes.grep(AsciiChem::Model::Molecule)
  node = components.length > 1 ? formula : components.first
  atoms = components.flat_map { |molecule| AsciiChem::Structure::Graph.build!(molecule).first }
  elements = atoms.map(&:element).uniq.join
  unless organic.match?(elements)
    skips[:elements] += 1
    next
  end
  tags = atoms.any? { |a| %w[S P].include?(a.element) } ? ['m3'] : []
  ingested[cid] = [smiles, AsciiChem::Molfile.write(node, layout: laid), tags]
  ingested_nodes[cid] = node
end
warn "ingested #{ingested.length} (laid: #{laid}, stereo-only: #{stereo_only}); skips #{skips.inspect}"

# Phase 3: the oracle reads the ingested list through SEGMENTED Sdf
# runs — one subprocess per segment instead of per structure. Within a
# segment the oracle emits the structures in input order and silently
# skips any that fail, so a segment whose emitted count matches its
# input count aligns positionally; a mismatched segment (a failed
# record somewhere inside) falls back to the per-record runs, which
# are the original importer's exact semantics.
SEGMENT = 500
rows = []
disagreements = []
retried = []
skips[:oracle_error] = 0
Dir.mktmpdir do |dir|
  ingested.each_slice(SEGMENT).with_index do |segment, seg_index|
    seg_path = File.join(dir, "seg-#{seg_index}.sdf")
    File.open(seg_path, 'w') do |f|
      segment.each do |_cid, (smiles, molfile, _tags)|
        f.write(molfile)
        f.write("$$$$\n")
      end
    end
    out = File.join(dir, 'o.txt')
    log = File.join(dir, 'o.log')
    system('inchi-1', seg_path, out, log, '-AuxNone', '-NoLabels', '-Key',
           out: File::NULL, err: File::NULL)
    txt = File.read(out)
    emitted = txt.scan(/^(InChI=\S+)\nInChIKey=(\S+)\n/)

    aligned = emitted.length == segment.length
    segment.each_with_index do |(cid, (smiles, molfile, tags)), index|
      _triple_smiles, pubchem_inchi, pubchem_key = triples[cid]
      oracle_inchi, oracle_key =
        if aligned
          emitted[index]
        else
          File.write(File.join(dir, 'one.mol'), molfile)
          system('inchi-1', File.join(dir, 'one.mol'), out, log,
                 '-AuxNone', '-NoLabels', '-Key', out: File::NULL, err: File::NULL)
          one = File.read(out)
          [one[/^InChI=\S+/], one[/^InChIKey=(\S+)/, 1]]
        end
      if oracle_inchi.nil? || oracle_key.nil?
        skips[:oracle_error] += 1
        next
      end
      if oracle_inchi != pubchem_inchi || oracle_key != pubchem_key
        # The second chance: re-draw with the elkrb base (the fused-
        # polycycle and multi-component second chance) and re-run the
        # oracle on the single record; a match records the elkrb
        # drawing. The node comes from the ingest bookkeeping — this
        # record's own parsed model, never a stale loop variable.
        elkrb = ElkrbBaseWriter.new(ingested_nodes[cid]).write
        File.write(File.join(dir, 'retry.mol'), elkrb)
        system('inchi-1', File.join(dir, 'retry.mol'), out, log,
               '-AuxNone', '-NoLabels', '-Key', out: File::NULL, err: File::NULL)
        retried_text = File.read(out)
        retry_inchi = retried_text[/^InChI=\S+/]
        retry_key = retried_text[/^InChIKey=(\S+)/, 1]
        if retry_inchi == pubchem_inchi && retry_key == pubchem_key
          retried << cid
          rows << { 'id' => "identity/#{prefix}-#{rows.length + 1}", 'structureClass' => 'breadth',
                    'tags' => tags, 'smiles' => smiles, 'molfile' => elkrb,
                    'inchi' => retry_inchi, 'inchikey' => retry_key }
          break if rows.length >= limit
          next
        end
        disagreements << { smiles: smiles, pubchem: pubchem_inchi, oracle: oracle_inchi }
        next
      end
      rows << { 'id' => "identity/#{prefix}-#{rows.length + 1}", 'structureClass' => 'breadth',
                'tags' => tags, 'smiles' => smiles, 'molfile' => molfile,
                'inchi' => oracle_inchi, 'inchikey' => oracle_key }
      break if rows.length >= limit
    end
    break if rows.length >= limit
  end
end

warn "recorded #{rows.length} (#{retried.length} on the elkrb base); disagreements #{disagreements.length}; skips #{skips.inspect}"
File.write(out_path, JSON.pretty_generate(rows) + "\n")
File.write(triage_path, disagreements.map(&:inspect).join("\n") + "\n") if triage_path
