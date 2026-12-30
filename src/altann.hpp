// Adapted from UniAnn by Aleksey Zimin and contributors. See THIRD_PARTY.md.
#pragma once
// Seven DP states: N (intergenic), E0-E2 (exon by codon frame), I0-I2 (intron
// by the frame of the exon before it). All coordinates are zero-based.
#include <algorithm>
#include <array>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
static const int NUM_STATES = 7;

// Scores at or below this are forbidden; the model's own penalties are finite.
static const double NEG_INF = -1e9;
static const int MIN_INTRON = 40;
static const int MIN_EXON   = 3;
static const int MIN_INTER  = 30;
static const int MIN_SINGLE = 100;

inline bool is_exon(int s) { return s == 1 || s == 2 || s == 3; }
inline bool is_intron(int s) { return s == 4 || s == 5 || s == 6; }

// Path history that the transition rules read. Only the replay in
// evaluate_transition uses it; the search tracks segment ages instead.
struct PathMetadata {
    int intron_len = 0;
    int exon_len = 0;
    int inter_len = 0;
    int exon_from = 0;
    // The state before the cell carrying this metadata.
    int predecessor_state = -1;
    // Spliced coding sequence through position-2, excluding donor/acceptor
    // motifs. Delay by two bases because DP switches follow motif starts.
    array<char, 2> coding_suffix{};
    int coding_suffix_length = 0;
    bool coding_started = false;
};

struct GenomicInterval {
    int start_0based = 0;
    int end_0based_exclusive = 0;
    bool operator==(const GenomicInterval &other) const {
        return start_0based == other.start_0based &&
               end_0based_exclusive == other.end_0based_exclusive;
    }
    bool operator<(const GenomicInterval &other) const {
        return tie(start_0based, end_0based_exclusive) <
               tie(other.start_0based, other.end_0based_exclusive);
    }
};

struct SpliceJunction {
    // Both coordinates are the first intronic bases of their motifs.  The
    // interval is [donor_0based, acceptor_0based + 2).
    int donor_0based = -1;
    int acceptor_0based = -1;
    char strand = '+';
    bool operator==(const SpliceJunction &other) const {
        return donor_0based == other.donor_0based &&
               acceptor_0based == other.acceptor_0based &&
               strand == other.strand;
    }
};

struct TranscriptAnnotation {
    string sequence_id;
    char strand = '+';
    int genomic_start_0based = -1;
    int genomic_end_0based_exclusive = -1;
    int path_start = -1;
    int path_end = -1;
    vector<GenomicInterval> exons;
    vector<GenomicInterval> cds_intervals;
    vector<SpliceJunction> junctions;
    double score = NEG_INF;
};

// Emissions are stored as float, as the producers round them to decimal text.
// Accumulated path scores use double.
template <class T>
struct PositionWindow {
    const T *values = nullptr;
    int first = 0;
    int count = 0;
    const T &operator[](int position) const {
        assert(position >= first && position - first < count);
        return values[position - first];
    }
};

// Scores are only readable inside one loaded window, addressed by sequence
// position. The sequence stays available for the whole record.
struct ModelInputs {
    PositionWindow<array<float, NUM_STATES>> emit;
    PositionWindow<double> gt_score;
    PositionWindow<double> ag_score;
    PositionWindow<double> atg_score;
    PositionWindow<double> stop_score;
    const vector<char> &seq;
};

// One loaded interval of the score tables.
class ScoreWindow {
public:
    ModelInputs inputs() const;
private:
    friend class ScoreSource;
    const vector<char> *seq_ = nullptr;
    int first_ = 0;
    vector<array<float, NUM_STATES>> emit_;
    array<vector<double>, 4> sparse_;  // GT, AG, ATG, stop
};

// Validates the score tables once, then serves any interval on demand. Emissions
// stay in the input file behind a position index; only the motif tables, which
// are sparse, are held in memory.
class ScoreSource {
public:
    struct ByteRange { uint64_t begin = numeric_limits<uint64_t>::max(); uint64_t end = 0; };
    ScoreSource(const vector<char> &seq, const string &emissions, const array<string, 4> &sparse);
    int length() const { return static_cast<int>(seq_.size()); }
    // Interval [first, last], clipped to the sequence. Thread-safe.
    ScoreWindow window(int first, int last) const;
private:
    struct SparseScores { vector<int> positions; vector<double> values; };
    const vector<char> &seq_;
    string emissions_path_;
    vector<ByteRange> emission_ranges_;
    array<SparseScores, 4> sparse_;
};

// Forward walk over the sequence, holding one block of scores at a time.
class ScoreCursor {
public:
    explicit ScoreCursor(const ScoreSource &source) : source_(source) {}
    // Scores for a transition into position, including its motif offsets.
    ModelInputs at(int position);
private:
    const ScoreSource &source_;
    ScoreWindow window_;
    int loaded_last_ = -1;
};

// Decoding a transition reads the destination, its successor (TAG/AG emission
// rule) and up to two earlier bases (motif starts).
inline ScoreWindow transition_window(const ScoreSource &source, int first_position, int last_position) {
    return source.window(first_position - 2, last_position + 1);
}

struct TransitionResult {
    bool allowed = false;
    double transition_score = NEG_INF;
    double emission_score = NEG_INF;
    PathMetadata next_metadata;
};

// RNA introns that may widen a locus's flank: zero-based half-open [GT, AG + 2)
// in input coordinates, sorted by start and by end.
struct FlankJunctions {
    vector<pair<int, int>> by_start, by_end;
    // Optional read counts (third column), keyed like by_start; empty without counts.
    vector<double> reads_by_start;
    double median_reads = 0;
    double reads(int start, int end) const;  // -1 when the intron is absent
};
FlankJunctions read_flank_junctions(const string &path, int sequence_length);

// Local K grows with the reference's CDS exon count n:
// min(cap, ceil(base + scale * (exp(rate * (n - 1)) - 1))).
struct AdaptiveK {
    double base = 5, scale = 20, rate = 0.1;
    int cap = 40;
    int budget(size_t exon_count) const;
};
AdaptiveK parse_adaptive_k(const string &spec);

struct Options {
    int k = 0;  // fixed local K; 0 selects the adaptive rule
    AdaptiveK adaptive;
    int flank = 1000;
    // A side's flank grows to the far end of the farthest RNA intron leaving
    // the reference from inside its span, plus pad, at most cap.
    string flank_junctions_filename;
    shared_ptr<const FlankJunctions> flank_junctions;
    int flank_junction_pad = 1000;
    // Keep an intron only if its reads reach this fraction of the median reads
    // of the reference's own CDS introns (the file's median when none is present).
    double flank_junction_min_fraction = 0;
    int flank_junction_cap = 50000;
    int threads = 0;
    string output_filename;
    string report_filename;
    string models_filename;
    bool raw = false;
    bool global_only = false;
};

struct Fasta { string id; vector<char> sequence; };

// Run-length encoded state path over a whole sequence.
class StatePath {
public:
    StatePath() = default;
    // Runs in ascending start order.
    StatePath(vector<int> run_starts, vector<int8_t> run_states, int length)
        : run_starts_(std::move(run_starts)), run_states_(std::move(run_states)), length_(length) {}
    int size() const { return length_; }
    int run_index(int position) const {
        return static_cast<int>(upper_bound(run_starts_.begin(), run_starts_.end(), position) - run_starts_.begin()) - 1;
    }
    int operator[](int position) const { return run_states_[run_index(position)]; }
    // First position of the run containing position.
    int run_start(int position) const { return run_starts_[run_index(position)]; }
    const vector<int> &run_starts() const { return run_starts_; }
    const vector<int8_t> &run_states() const { return run_states_; }
private:
    vector<int> run_starts_;
    vector<int8_t> run_states_;
    int length_ = 0;
};

struct LocalPathResult {
    StatePath path;
    double score;
    // One ATG score per gene on the path, in genomic order.
    vector<double> start_scores;
};

Fasta read_fasta(const string &path);
int splice_motif_start_0based(int);
int codon_start_0based(int);
// Emission of state at position, with the TAG/AG convention of the inputs.
double emission(int position, int state, const ModelInputs &);
// The model, one transition at a time. The search must agree with it; the
// reference path and scored models are replayed with it.
TransitionResult evaluate_transition(int, int, int, const PathMetadata &, const ModelInputs &);
// Metadata of an intergenic cell at position in a run that began at run_start.
PathMetadata intergenic_metadata(int position, int run_start);

// Best path over the whole sequence (exact, K = 1).
StatePath decode_global(const ScoreSource &);
// Best K paths over [left, right], both ends in N; the intergenic run at left
// began at run_start <= left. Paths are in descending score order.
vector<LocalPathResult> search_paths(int left, int right, int run_start, const ModelInputs &, int k);

vector<TranscriptAnnotation> build_transcript_annotations(const vector<int> &, const vector<int> &, const string &);
vector<TranscriptAnnotation> build_transcript_annotations(const StatePath &, const string &);
string intron_chain_key(const TranscriptAnnotation &);
string full_transcript_key(const TranscriptAnnotation &);
string classify_splice_difference(const TranscriptAnnotation &, const TranscriptAnnotation &);
double splice_site_jaccard(const TranscriptAnnotation &, const TranscriptAnnotation &);
string tsv_escape_chain(const TranscriptAnnotation &);
void write_hierarchical_transcript(ostream &, const TranscriptAnnotation &, const string &, const string &);
void run_model_scoring(const string &, const vector<TranscriptAnnotation> &, const StatePath &, const ScoreSource &, const Options &);
void run_local_k_best(const string &, const vector<TranscriptAnnotation> &, const StatePath &, const ScoreSource &, const Options &);

// Stage the complete output bundle; preserve prior files if publication fails.
void write_output_bundle(const vector<pair<string, string>> &files);
