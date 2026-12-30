// Adapted from UniAnn by Aleksey Zimin and contributors. See THIRD_PARTY.md.
#include "altann.hpp"
#ifdef _OPENMP
#include <omp.h>
#endif
#include <climits>
#include <chrono>
#include <numeric>

// Each reference gene of the global path is redecoded with its best K paths in
// a window around it. Search, annotation ranking, and per-locus output are
// separate steps; the runner only orchestrates parallel work and publishes the
// ordered output bundle.
namespace {
struct LocalKBestCandidate {
    int rank;
    double score;        // score of the whole local path this gene belongs to
    double score_delta;
    double actual_start_score;
    int genes_in_path = 1;
    int gene_in_path = 1;
    string classification;
    double splice_jaccard = 1.0;
    bool identical_to_reference;
    TranscriptAnnotation transcript;
};

struct LocusOutput {
    string gff, reference, report, error;
    double search_seconds = 0;
    int window_length = 0;
};

// Coding intervals are ordered by genomic coordinate. Require a shared coding
// base, rather than overlapping transcript spans: a separate gene can sit
// entirely inside this reference's intron or within its search flank.
bool shares_cds_base(const TranscriptAnnotation &reference,
                     const TranscriptAnnotation &candidate) {
    if (reference.sequence_id != candidate.sequence_id ||
        reference.strand != candidate.strand) return false;
    size_t i = 0, j = 0;
    while (i < reference.cds_intervals.size() &&
           j < candidate.cds_intervals.size()) {
        const auto &a = reference.cds_intervals[i];
        const auto &b = candidate.cds_intervals[j];
        if (max(a.start_0based, b.start_0based) <
            min(a.end_0based_exclusive, b.end_0based_exclusive)) return true;
        if (a.end_0based_exclusive <= b.end_0based_exclusive) ++i;
        else ++j;
    }
    return false;
}

vector<LocalKBestCandidate> rank_annotations(
    const vector<LocalPathResult> &paths, const TranscriptAnnotation &ref,
    const string &seqid, double ref_fixed_score, int K, bool raw = false
) {
    vector<LocalKBestCandidate> unique_candidates;
    set<string> seen;
    const string ref_key = full_transcript_key(ref);

    int rank_count = 0;
    for (const auto &path : paths) {
        if (raw) ++rank_count;
        auto anns = build_transcript_annotations(path.path, seqid);
        // Start scores follow the path's N -> E switches. Match them to genes by
        // start codon, so a gene the builder drops cannot shift later scores.
        vector<int> gene_starts;
        {
            const auto &starts = path.path.run_starts();
            const auto &states = path.path.run_states();
            for (size_t r = 1; r < states.size(); ++r)
                if (states[r - 1] == 0 && is_exon(states[r]))
                    gene_starts.push_back(codon_start_0based(starts[r]));
        }
        const auto start_score_of = [&](const TranscriptAnnotation &ann) {
            for (size_t i = 0; i < gene_starts.size() && i < path.start_scores.size(); ++i)
                if (gene_starts[i] == ann.genomic_start_0based) return path.start_scores[i];
            return NEG_INF;
        };
        vector<size_t> retained;
        size_t overlapping = 0;
        for (size_t j = 0; j < anns.size(); ++j) {
            const bool overlaps = shares_cds_base(ref, anns[j]);
            overlapping += overlaps;
            if (raw || overlaps) retained.push_back(j);
        }
        if (retained.empty()) continue;

        if (!raw) {
            string key;
            for (size_t j : retained) key += full_transcript_key(anns[j]) + "|";
            if (!seen.insert(key).second) continue;
            ++rank_count;
        }

        for (size_t j : retained) {
            auto &ann = anns[j];
            const bool overlaps = !raw || shares_cds_base(ref, ann);
            ann.score = path.score;

            LocalKBestCandidate cand;
            cand.rank = rank_count;
            cand.score = path.score;
            cand.score_delta = path.score - ref_fixed_score;
            cand.actual_start_score = start_score_of(ann);
            // Preserve original path membership and start-score indexing even
            // when unrelated genes were omitted from the exported annotation.
            cand.genes_in_path = static_cast<int>(anns.size());
            cand.gene_in_path = static_cast<int>(j) + 1;
            // Two disjoint intronless genes would otherwise compare as identical.
            cand.classification = overlaps ? classify_splice_difference(ref, ann)
                                           : "no_cds_overlap";
            cand.splice_jaccard = overlaps ? splice_site_jaccard(ref, ann) : 0.0;
            cand.identical_to_reference =
                (overlapping == 1 && overlaps && full_transcript_key(ann) == ref_key);
            cand.transcript = std::move(ann);
            unique_candidates.push_back(std::move(cand));
        }
        if (rank_count >= K) break;
    }

    return unique_candidates;
}

// Establish the reference's window and prefix history, then score its best
// path and alternatives on precisely the same interval and initial condition.
LocusOutput decode_locus(
    size_t ref_idx, const string &seqid,
    const vector<TranscriptAnnotation> &references,
    const StatePath &global_path_states, const ScoreSource &source, const Options &options, int k
) {
    const int L = source.length();
    ostringstream gff_out, reference_out, tsv_out;
    tsv_out << setprecision(17);
    const auto &ref = references[ref_idx];

    int requested_left = (ref_idx == 0) ? 0 : references[ref_idx - 1].path_end;
    int requested_right = (ref_idx == references.size() - 1)
        ? L - 1 : references[ref_idx + 1].path_start - 1;
    {
        int left_flank = options.flank, right_flank = options.flank;
        if (options.flank_junctions) {
            const int start = ref.genomic_start_0based, end = ref.genomic_end_0based_exclusive;
            const auto &junctions = *options.flank_junctions;
            // Relative support: a fraction of the median reads of this reference's
            // own CDS introns, or of the whole file when none of them is present.
            double min_reads = 0;
            if (options.flank_junction_min_fraction > 0) {
                vector<double> own;
                for (size_t k = 0; k + 1 < ref.cds_intervals.size(); ++k) {
                    const double n = junctions.reads(ref.cds_intervals[k].end_0based_exclusive,
                                                     ref.cds_intervals[k + 1].start_0based);
                    if (n >= 0) own.push_back(n);
                }
                double median = junctions.median_reads;
                if (!own.empty()) {
                    sort(own.begin(), own.end());
                    const size_t n = own.size();
                    median = n % 2 ? own[n / 2] : (own[n / 2 - 1] + own[n / 2]) / 2;
                }
                min_reads = options.flank_junction_min_fraction * median;
            }
            const auto supported = [&](const pair<int, int> &j) {
                return min_reads <= 0 || junctions.reads(j.first, j.second) >= min_reads;
            };
            // Left: the intron ends (acceptor-side exon starts) inside the span and
            // starts before it. by_end is sorted by end.
            // The donor-side exon ends at base it->first - 1, before the span.
            int farthest = INT_MAX;
            for (auto it = lower_bound(junctions.by_end.begin(), junctions.by_end.end(), make_pair(start, INT_MIN),
                     [](const pair<int, int> &j, const pair<int, int> &key) { return j.second < key.first; });
                 it != junctions.by_end.end() && it->second < end; ++it)
                if (it->first <= start && supported(*it)) farthest = min(farthest, it->first);
            if (farthest != INT_MAX)
                left_flank = max(left_flank, min(options.flank_junction_cap,
                                                 start + 1 - farthest + options.flank_junction_pad));
            // Right: the intron starts (donor-side exon ends) inside the span and
            // ends after it.
            // The acceptor-side exon starts at base it->second, after the span.
            farthest = INT_MIN;
            for (auto it = lower_bound(junctions.by_start.begin(), junctions.by_start.end(), make_pair(start + 1, INT_MIN));
                 it != junctions.by_start.end() && it->first <= end; ++it)
                if (it->second >= end && supported(*it)) farthest = max(farthest, it->second);
            if (farthest != INT_MIN)
                right_flank = max(right_flank, min(options.flank_junction_cap,
                                                   farthest + 1 - end + options.flank_junction_pad));
        }
        requested_left = max(requested_left, ref.genomic_start_0based - left_flank);
        requested_right = static_cast<int>(min<long long>(requested_right,
            static_cast<long long>(ref.genomic_end_0based_exclusive) - 1 + right_flank));
    }

    // Complete annotations omit terminal partial genes and invalid structures,
    // but those coding segments still exist in the global state path. Extend
    // each flank only through the contiguous N run adjoining this reference;
    // otherwise its requested endpoint could fall inside an omitted neighbor.
    int L_bound = ref.path_start - 1;
    int R_bound = ref.path_end;
    if (L_bound < 0 || R_bound >= L || L_bound >= R_bound ||
        global_path_states[L_bound] != 0 || global_path_states[R_bound] != 0) {
        throw runtime_error("Reference gene " + to_string(ref_idx + 1) +
                            " has invalid intergenic boundary anchors");
    }
    while (L_bound > requested_left && global_path_states[L_bound - 1] == 0)
        --L_bound;
    while (R_bound < requested_right && global_path_states[R_bound + 1] == 0)
        ++R_bound;

    const auto window = transition_window(source, L_bound, R_bound);
    const auto inputs = window.inputs();
    // The intergenic run at L_bound began where the global path's run began.
    const int run_start = global_path_states.run_start(L_bound);
    double ref_fixed_score = inputs.emit[L_bound][0];
    PathMetadata ref_meta = intergenic_metadata(L_bound, run_start);
    int ref_cur_state = 0;
    for (int p = L_bound + 1; p <= R_bound; p++) {
        int next_state = global_path_states[p];
        TransitionResult eval = evaluate_transition(p, ref_cur_state, next_state, ref_meta, inputs);
        if (!eval.allowed) {
            throw runtime_error("Forbidden reference transition for gene " + to_string(ref_idx + 1) + " at position " + to_string(p + 1));
        }
        ref_fixed_score += eval.transition_score + eval.emission_score;
        ref_meta = eval.next_metadata;
        ref_cur_state = next_state;
    }

    {
        auto reference = ref;
        reference.score = ref_fixed_score;
        const string locus = "locus" + to_string(ref_idx + 1);
        const string gene = locus + ".reference.g1";
        reference_out << ref.sequence_id << "\tAltAnn\tlocus\t" << L_bound + 1
                      << '\t' << R_bound + 1 << "\t.\t+\t.\tID=" << locus << '\n';
        reference_out << ref.sequence_id << "\tAltAnn\tgene\t" << ref.genomic_start_0based + 1
                      << '\t' << ref.genomic_end_0based_exclusive
                      << "\t.\t+\t.\tID=" << gene << ";Parent=" << locus << '\n';
        write_hierarchical_transcript(reference_out, reference, gene, gene + ".t1");
    }

    if (options.global_only) {
        LocusOutput reference_only;
        reference_only.reference = reference_out.str();
        return reference_only;
    }

    const auto search_begin = chrono::steady_clock::now();
    const auto paths = search_paths(L_bound, R_bound, run_start, inputs, k);
    const double search_seconds = chrono::duration<double>(chrono::steady_clock::now() - search_begin).count();

    const auto unique_candidates = rank_annotations(paths, ref, seqid, ref_fixed_score, k, options.raw);

    // The search interval is reported as a locus; each gene of each ranked
    // path becomes its own gene record inside it.
    string locus_id = "locus" + to_string(ref_idx + 1);
    if (!unique_candidates.empty()) {
        gff_out << ref.sequence_id << "\tAltAnn\tlocus\t"
            << L_bound + 1 << '\t' << R_bound + 1
            << "\t.\t+\t.\tID=" << locus_id << "\n";
    }

    for (const auto &cand : unique_candidates) {
        string g_id = locus_id + ".k" + to_string(cand.rank) +
                      ".g" + to_string(cand.gene_in_path);
        string t_id = g_id + ".t1";

        gff_out << cand.transcript.sequence_id << "\tAltAnn\tgene\t"
            << cand.transcript.genomic_start_0based + 1 << '\t'
            << cand.transcript.genomic_end_0based_exclusive
            << "\t.\t+\t.\tID=" << g_id
            << ";Parent=" << locus_id << "\n";
        write_hierarchical_transcript(gff_out, cand.transcript, g_id, t_id);

        tsv_out << (ref_idx + 1) << '\t'
                << cand.rank << '\t'
                << cand.genes_in_path << '\t'
                << cand.gene_in_path << '\t'
                << (ref.genomic_start_0based + 1) << '\t'
                << ref.genomic_end_0based_exclusive << '\t'
                << (cand.transcript.genomic_start_0based + 1) << '\t'
                << cand.transcript.genomic_end_0based_exclusive << '\t'
                << cand.score << '\t'
                << ref_fixed_score << '\t'
                << cand.score_delta << '\t'
                << cand.actual_start_score << '\t'
                << tsv_escape_chain(cand.transcript) << '\t'
                << tsv_escape_chain(ref) << '\t'
                << (cand.identical_to_reference ? "1" : "0") << '\t'
                << cand.classification << '\t' << L_bound + 1 << '\t'
                << R_bound + 1 << '\t' << L_bound - run_start + 1 << '\t'
                << cand.splice_jaccard << '\t' << k << '\n';
    }

    LocusOutput output;
    output.gff = gff_out.str();
    output.reference = reference_out.str();
    output.report = tsv_out.str();
    output.search_seconds = search_seconds;
    output.window_length = R_bound - L_bound + 1;
    return output;
}
} // namespace

void run_local_k_best(
    const string &seqid,
    const vector<TranscriptAnnotation> &references,
    const StatePath &global_path,
    const ScoreSource &source,
    const Options &options
) {
    ostringstream gff_out, reference_out, tsv_out;
    gff_out << "##gff-version 3\n";
    reference_out << "##gff-version 3\n";
    tsv_out << "reference_gene_index\trank\tgenes_in_path\tgene_in_path\t"
            << "reference_start_1based\t"
            << "reference_end_1based\tcandidate_start_1based\t"
            << "candidate_end_1based\tfixed_interval_score\t"
            << "reference_fixed_interval_score\tscore_delta\t"
            << "actual_start_score\tintron_chain\t"
            << "reference_intron_chain\t"
            << "identical_to_reference\tclassification\twindow_start_1based\twindow_end_1based\tinitial_inter_len\t"
            << "splice_site_jaccard\tsearch_k\n";

    // Each locus writes to independent buffers. Flush by reference index after
    // the parallel region, so scheduling never changes IDs or record order.
    vector<LocusOutput> outputs(references.size());
    // There cannot be more loci than sequence bases (an int-sized input).
    // A signed canonical loop is also accepted by older OpenMP front ends.
    const int locus_count = static_cast<int>(references.size());
    vector<int> locus_k;
    locus_k.reserve(references.size());
    for (const auto &reference : references)
        locus_k.push_back(options.global_only ? 0 : options.k > 0 ? options.k : options.adaptive.budget(reference.cds_intervals.size()));
    #ifdef _OPENMP
    const int requested_threads = options.threads > 0 ? options.threads : omp_get_num_procs();
    const int thread_count = max(1, min(requested_threads, static_cast<int>(references.size())));
    #pragma omp parallel for schedule(dynamic) num_threads(thread_count)
    #endif
    for (int ref_idx = 0; ref_idx < locus_count; ++ref_idx) {
        try {
            outputs[ref_idx] = decode_locus(ref_idx, seqid, references,
                global_path, source, options, locus_k[ref_idx]);
        }
        catch (const exception &error) { outputs[ref_idx].error = error.what(); }
        catch (...) { outputs[ref_idx].error = "Unknown decoder error"; }
    }
    // Exceptions cannot cross an OpenMP boundary. Report them on the caller.
    double search_seconds = 0, max_search_seconds = 0;
    size_t positions = 0;
    int longest_window = 0;
    long double weighted_k = 0;
    for (size_t i = 0; i < outputs.size(); ++i) {
        const auto &result = outputs[i];
        if (!result.error.empty()) throw runtime_error(result.error);
        search_seconds += result.search_seconds;
        max_search_seconds = max(max_search_seconds, result.search_seconds);
        positions += result.window_length;
        longest_window = max(longest_window, result.window_length);
        weighted_k += static_cast<long double>(locus_k[i]) * result.window_length;
        gff_out << result.gff;
        reference_out << result.reference;
        tsv_out << result.report;
    }
    cerr << setprecision(6) << "search_stats\tloci=" << references.size()
         << "\twindow_bases=" << positions << "\tlongest_window=" << longest_window
         << "\tsum_search_seconds=" << search_seconds << "\tmax_locus_seconds=" << max_search_seconds
         << "\tmean_k=" << (locus_k.empty() ? 0.0 : accumulate(locus_k.begin(), locus_k.end(), 0.0) / locus_k.size())
         << "\twindow_weighted_k=" << (positions ? double(weighted_k / positions) : 0.0) << '\n';
    write_output_bundle({{options.output_filename, gff_out.str()},
                         {options.output_filename + ".reference.gff", reference_out.str()},
                         {options.report_filename, tsv_out.str()}});
}
