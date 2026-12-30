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
    out << "Usage: altann-core FASTA EMISSIONS GT AG ATG STOP --output FILE --report FILE [options]\n"
        << "Decode the best path of one oriented sequence, then the best K paths around each of its genes.\n"
        << "  --global-only      Write the global reference without local search.\n"
        << "  --k N              Fixed local K (default: adaptive, see --adaptive-k).\n"
        << "  --adaptive-k B,S,R,CAP  K = min(CAP, ceil(B + S (exp(R (exons - 1)) - 1))) by the\n"
        << "                     reference's CDS exon count (default 5,20,0.1,40).\n"
        << "  --flank N          Bases searched on each side of a reference gene (default 1000).\n"
        << "  --flank-junctions FILE  Widen a side to reach RNA introns leaving the reference:\n"
        << "                     rows START END [READS], zero-based half-open [GT, AG + 2). A side grows to\n"
        << "                     the far end of such an intron plus --flank-junction-pad (1000), at most\n"
        << "                     --flank-junction-cap (50000). --flank-junction-min-fraction F keeps an intron\n"
        << "                     only with reads >= F x the median of the reference's own CDS introns.\n"
        << "  --raw              Write every gene of every path, without overlap filter or deduplication.\n"
        << "  --score-models FILE  Score CDS models instead (rows ID<TAB>start-end,... zero-based\n"
        << "                     half-open); --report is unused.\n"
        << "  --threads N        Worker threads (0 or auto: all available CPUs).\n";
}
}
int main(int argc, char **argv) {
    try {
        if (argc == 2 && string(argv[1]) == "--help") { usage(cout); return 0; }
        if (argc < 7) { usage(cerr); return 2; }
        Options options;
        for (int arg = 7; arg < argc; ++arg) {
            const string name = argv[arg];
            if (name == "--global-only") { options.global_only = true; continue; }
            if (name == "--raw") { options.raw = true; continue; }
            if (arg + 1 >= argc) throw runtime_error("Missing value for " + name);
            const string value = argv[++arg];
            if (name == "--output") options.output_filename = value;
            else if (name == "--report") options.report_filename = value;
            else if (name == "--score-models") options.models_filename = value;
            else if (name == "--k") {
                options.k = integer_option(value, name);
                if (options.k < 1 || options.k > 32767) throw runtime_error("K must be between 1 and 32767");
            }
            else if (name == "--adaptive-k") options.adaptive = parse_adaptive_k(value);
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
            else if (name == "--threads") options.threads = value == "auto" ? 0 : integer_option(value, name);
            else throw runtime_error("Unknown option: " + name);
        }
        const int max_distance = numeric_limits<int>::max() / 2;
        if (options.flank < 0 || options.flank > max_distance)
            throw runtime_error("Flank must be a nonnegative supported distance");
        if (options.flank_junction_pad < 0 || options.flank_junction_cap < 0 ||
            options.flank_junction_cap > max_distance)
            throw runtime_error("Flank junction pad and cap must be nonnegative supported distances");
        if (options.threads < 0) throw runtime_error("Threads must be nonnegative");
        const bool scoring = !options.models_filename.empty();
        if (options.output_filename.empty() || (!scoring && options.report_filename.empty()))
            throw runtime_error(scoring ? "--output is required" : "Both --output and --report are required");
        if (scoring && (options.raw || !options.report_filename.empty()))
            throw runtime_error("--raw and --report cannot be combined with --score-models");
        // Resolve existing symlinks and relative components before opening
        // outputs, so a typo cannot replace an input or alias another output.
        vector<string> input_paths(argv + 1, argv + 7);
        if (scoring) input_paths.push_back(options.models_filename);
        if (!options.flank_junctions_filename.empty()) input_paths.push_back(options.flank_junctions_filename);
        vector<string> outputs{options.output_filename};
        if (!scoring) {
            outputs.push_back(options.report_filename);
            outputs.push_back(options.output_filename + ".reference.gff");
        }
        set<filesystem::path> output_paths;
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
        const ScoreSource source(fasta.sequence, argv[2], {argv[3], argv[4], argv[5], argv[6]});
        if (!options.flank_junctions_filename.empty()) {
            options.flank_junctions = make_shared<const FlankJunctions>(
                read_flank_junctions(options.flank_junctions_filename, source.length()));
            if (options.flank_junction_min_fraction > 0 && options.flank_junctions->reads_by_start.empty())
                throw runtime_error("--flank-junction-min-fraction needs read counts in the junction file");
        }
        const auto global_path = decode_global(source);
        const auto references = build_transcript_annotations(global_path, fasta.id);
        if (scoring) {
            run_model_scoring(fasta.id, references, global_path, source, options);
            cerr << "Scored models against " << references.size() << " reference loci\n";
        } else {
            run_local_k_best(fasta.id, references, global_path, source, options);
            cerr << "Decoded " << references.size() << " reference loci\n";
        }
        return 0;
    } catch (const exception &error) {
        cerr << "altann-core: " << error.what() << '\n';
        return 1;
    }
}
