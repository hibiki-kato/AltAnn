#include "altann.hpp"
#include <filesystem>

namespace {
int integer_option(const string &value, const string &name) {
    size_t end = 0;
    int number;
    try { number = stoi(value, &end); }
    catch (const exception &) { throw runtime_error("Invalid integer for " + name); }
    if (end != value.size()) throw runtime_error("Invalid integer for " + name);
    return number;
}
void usage(ostream &out) {
    out << "Usage: altann-core FASTA EMISSIONS GT AG ATG STOP\n"
        << "  --output FILE --report FILE [--k 10] [--flank 1000] [--threads 0]\n"
        << "  [--traceback-memory 1024] MB of traceback shared by concurrent loci; the rest spills to a temporary file.\n"
        << "  [--spill-dir DIR] Directory for that file (default: the output's directory).\n"
        << "  [--metadata-states] Exact K-best: keep K paths per state and transition-relevant metadata.\n"
        << "  [--coarse-baseline] Use the seven-state global decoder for comparisons.\n"
        << "    The default (--exact-baseline) uses exact K=1 over the whole sequence.\n"
        << "  [--adaptive-k linear,BASE,SLOPE | shifted-exp,BASE,SCALE,RATE] Use the global\n"
        << "    reference CDS exon count to choose local K; --k is the hard cap.\n"
        << "  [--verify-exact] With --metadata-states, replay every path with raw metadata and check its score.\n"
        << "  [--raw] Write every gene of every decoded path, with no overlap filter or deduplication.\n"
        << "  [--flank-cds-cap] Each locus's flank is min(--flank, its reference's CDS bases).\n"
        << "  [--flank-junctions FILE] Widen each side's flank to reach RNA introns leaving the\n"
        << "    reference: FILE rows are START END (zero-based half-open [GT, AG + 2)); a side grows to\n"
        << "    the farthest outside end of an intron with its other end inside the reference span,\n"
        << "    plus --flank-junction-pad (1000), at most --flank-junction-cap (50000).\n"
        << "    An optional third column gives read counts; --flank-junction-min-fraction F keeps an\n"
        << "    intron only with reads >= F x the median of the reference's own CDS introns (or of the file).\n"
        << "    --flank-junction-on-exon also requires the intron's inner end on a reference CDS exon.\n"
        << "  [--score-models FILE] Score supplied CDS models instead of K-best decoding;\n"
        << "    FILE rows are ID<TAB>start-end,... (zero-based half-open); --report is unused.\n"
        << "  [--force-junctions FILE] Decode the best gene through each row's introns and score it;\n"
        << "    FILE rows are ID<TAB>start-end,... introns [GT, AG + 2) (zero-based half-open).\n"
        << "Coordinates and sequence orientation follow the input FASTA.\n"
        << "Threads 0 selects available CPUs; flank -1 selects whole intergenic bounds.\n";
}
}
int main(int argc, char **argv) {
    try {
        if (argc == 2 && string(argv[1]) == "--help") { usage(cout); return 0; }
        if (argc < 7) { usage(cerr); return 2; }
        Options options;
        for (int arg = 7; arg < argc; ++arg) {
            const string name = argv[arg];
            if (name == "--raw") { options.raw = true; continue; }
            if (name == "--flank-cds-cap") { options.flank_cds_cap = true; continue; }
            if (name == "--flank-junction-on-exon") { options.flank_junction_on_exon = true; continue; }
            if (name == "--metadata-states") { options.metadata_states = true; continue; }
            if (name == "--exact-baseline") { options.coarse_baseline = false; continue; }
            if (name == "--coarse-baseline") { options.coarse_baseline = true; continue; }
            if (name == "--verify-exact") { options.verify_exact = true; continue; }
            if (arg + 1 >= argc) throw runtime_error("Missing value for " + name);
            const string value = argv[++arg];
            if (name == "--output") options.output_filename = value;
            else if (name == "--report") options.report_filename = value;
            else if (name == "--score-models") options.models_filename = value;
            else if (name == "--force-junctions") options.junctions_filename = value;
            else if (name == "--k") options.k = integer_option(value, name);
            else if (name == "--adaptive-k") options.adaptive_k_spec = value;
            else if (name == "--flank") options.flank = integer_option(value, name);
            else if (name == "--flank-junctions") options.flank_junctions_filename = value;
            else if (name == "--flank-junction-pad") options.flank_junction_pad = integer_option(value, name);
            else if (name == "--flank-junction-cap") options.flank_junction_cap = integer_option(value, name);
            else if (name == "--flank-junction-min-fraction") {
                size_t used = 0;
                options.flank_junction_min_fraction = stod(value, &used);
                if (used != value.size() || !(options.flank_junction_min_fraction >= 0))
                    throw runtime_error("Invalid --flank-junction-min-fraction: " + value);
            }
            else if (name == "--spill-dir") options.spill_dir = value;
            else if (name == "--threads") options.threads = value == "auto" ? 0 : integer_option(value, name);
            else if (name == "--traceback-memory") {
                const int megabytes = integer_option(value, name);
                if (megabytes < 0) throw runtime_error("--traceback-memory must be nonnegative");
                options.traceback_memory_bytes = static_cast<size_t>(megabytes) * 1024 * 1024;
            }
            else throw runtime_error("Unknown option: " + name);
        }
        if (options.k < 1 || options.k > 32767) throw runtime_error("K must be between 1 and 32767");
        if (options.flank < -1 || options.flank > numeric_limits<int>::max() / 2)
            throw runtime_error("Flank must be -1 or a nonnegative supported distance");
        if (options.flank_cds_cap && options.flank < 0)
            throw runtime_error("--flank-cds-cap needs a nonnegative --flank");
        if (!options.flank_junctions_filename.empty() && options.flank < 0)
            throw runtime_error("--flank-junctions needs a nonnegative --flank");
        if (options.flank_junction_pad < 0 || options.flank_junction_cap < 0 ||
            options.flank_junction_cap > numeric_limits<int>::max() / 2)
            throw runtime_error("Flank junction pad and cap must be nonnegative supported distances");
        if (options.threads < 0) throw runtime_error("Threads must be nonnegative");
        const bool forcing = !options.junctions_filename.empty();
        if (forcing && !options.models_filename.empty())
            throw runtime_error("--force-junctions cannot be combined with --score-models");
        const bool scoring = forcing || !options.models_filename.empty();
        parse_adaptive_k_rule(options.adaptive_k_spec, options.k);
        if (!options.adaptive_k_spec.empty() && scoring)
            throw runtime_error("--adaptive-k applies only to local K-best decoding");
        if (options.output_filename.empty() || (!scoring && options.report_filename.empty()))
            throw runtime_error(scoring ? "--output is required"
                                        : "Both --output and --report are required");
        if (scoring && options.raw)
            throw runtime_error("--raw cannot be combined with --score-models or --force-junctions");
        if (scoring && !options.report_filename.empty())
            throw runtime_error("--report cannot be combined with --score-models or --force-junctions");
        // Resolve existing symlinks and relative components before opening
        // outputs, so a typo cannot replace an input or alias another output.
        set<filesystem::path> output_paths;
        vector<string> input_paths(argv + 1, argv + 7);
        if (scoring) input_paths.push_back(forcing ? options.junctions_filename : options.models_filename);
        if (!options.flank_junctions_filename.empty()) input_paths.push_back(options.flank_junctions_filename);
        vector<string> outputs{options.output_filename};
        if (!scoring) {
            outputs.push_back(options.report_filename);
            outputs.push_back(options.output_filename + ".reference.gff");
        }
        for (const string &path : outputs) {
            const auto resolved = filesystem::weakly_canonical(filesystem::absolute(path));
            if (!output_paths.insert(resolved).second)
                throw runtime_error("Output files must have distinct paths");
            for (const string &input_path : input_paths) {
                const auto input = filesystem::weakly_canonical(filesystem::absolute(input_path));
                if (resolved == input || (filesystem::exists(path) && filesystem::exists(input)
                                         && filesystem::equivalent(path, input)))
                    throw runtime_error("Output path aliases an input: " + path);
            }
        }
        const auto fasta = read_fasta(argv[1]);
        const auto transitions = init_transitions();
        const ScoreSource source(fasta.sequence, transitions, argv[2],
                                 {argv[3], argv[4], argv[5], argv[6]});
        const auto baseline = options.coarse_baseline ? decode_baseline(source)
                                                       : decode_baseline_exact(source, options);
        if (!options.flank_junctions_filename.empty()) {
            options.flank_junctions = make_shared<const FlankJunctions>(
                read_flank_junctions(options.flank_junctions_filename, source.length()));
            if (options.flank_junction_min_fraction > 0 && options.flank_junctions->reads_by_start.empty())
                throw runtime_error("--flank-junction-min-fraction needs read counts in the junction file");
        }
        const auto references = build_transcript_annotations(baseline.states, fasta.id);
        if (forcing) {
            run_junction_forcing(fasta.id, references, baseline, source, options);
            cerr << "Forced junctions against " << references.size() << " reference loci\n";
            return 0;
        }
        if (scoring) {
            run_model_scoring(fasta.id, references, baseline, source, options);
            cerr << "Scored models against " << references.size() << " reference loci\n";
            return 0;
        }
        if (!run_local_k_best(fasta.id, references, baseline, source, options)) return 1;
        cerr << "Decoded " << references.size() << " reference loci\n";
        return 0;
    } catch (const exception &error) {
        cerr << "altann-core: " << error.what() << '\n';
        return 1;
    }
}
