#include "altann.hpp"
#include <deque>

// Exact K-best decoding, written as Viterbi over segments.
//
// A path is a chain of segments: intergenic (N), exon (E, one per codon frame)
// and intron (I, one per frame). Inside a segment the score only adds that
// state's emission at each base, so all rules of the model concern where a
// segment may end and the next begin (see docs/algorithm.md):
//
//   N -> E  start codon ATG at p-2..p in frame (p-2) mod 3, the intergenic
//           segment at least 28 bases old (2 within the first 30 bases)
//   E -> I  donor GT at p-1..p; first exon at least 2 bases old, later exon 5
//   I -> E  acceptor AG at p-1..p; intron at least 38 bases old; the frame
//           moves by the intron length; a codon split by the intron is no stop
//   E -> N  stop codon at p-2..p in frame (p-2) mod 3; a single-exon gene
//           younger than 101 bases pays a flat -1000 instead of the stop score
//   in-frame stop codon at p-4..p-2: exons of that frame older than 4 end
//
// Here p is the position being entered and a segment's age is p minus its
// first position. Young segments are kept one by one because their exits
// still depend on their age; once old enough, segments of one kind share all
// future rules and only the best K of them are kept. A path is stored as one
// record per segment, so the traceback grows with the number of segments, and
// records no longer reachable from a live path are dropped as decoding goes.
namespace {
constexpr uint32_t NO_RECORD = numeric_limits<uint32_t>::max();
constexpr double SHORT_SINGLE_EXON = -1e3;

struct Record { uint32_t parent; int start; int8_t state; };

// A partial path: its score through the last decoded base, and its last segment.
struct Path { double score; uint32_t record; };

bool better(const Path &a, const Path &b) {
    return a.score != b.score ? a.score > b.score : a.record < b.record;
}

void keep_best(vector<Path> &paths, int k) {
    if (static_cast<int>(paths.size()) > k) {
        partial_sort(paths.begin(), paths.begin() + k, paths.end(), better);
        paths.resize(k);
    } else {
        sort(paths.begin(), paths.end(), better);
    }
}

// Open segments of one kind (a state with one set of exit rules).
struct Open {
    struct Entry { int start; vector<Path> paths; };
    int state = 0;
    int mature = 1;          // age from which entries share every rule
    deque<Entry> young;      // younger entries, oldest first
    vector<Path> old;        // best K of the older entries

    bool empty() const { return young.empty() && old.empty(); }
    void promote(int p, int k) {
        if (young.empty() || p - young.front().start < mature) return;
        while (!young.empty() && p - young.front().start >= mature) {
            old.insert(old.end(), young.front().paths.begin(), young.front().paths.end());
            young.pop_front();
        }
        keep_best(old, k);
    }
    // Drop segments at least min_age old.
    void end_older(int p, int min_age) {
        if (min_age <= mature) old.clear();
        while (!young.empty() && p - young.front().start >= min_age) young.pop_front();
    }
    void advance(double emission) {
        if (emission <= NEG_INF) { young.clear(); old.clear(); return; }
        for (auto &path : old) path.score += emission;
        for (auto &entry : young)
            for (auto &path : entry.paths) path.score += emission;
    }
    // Visit paths in segments at least min_age old (min_age <= mature).
    template <class Visit> void visit(int p, int min_age, Visit &&visit) const {
        for (const auto &path : old) visit(path, mature);
        for (const auto &entry : young)
            if (p - entry.start >= min_age)
                for (const auto &path : entry.paths) visit(path, p - entry.start);
    }
    template <class Visit> void visit_all(Visit &&visit) {
        for (auto &path : old) visit(path);
        for (auto &entry : young)
            for (auto &path : entry.paths) visit(path);
    }
};

bool is_stop(char a, char b, char c) {
    return a == 'T' && ((b == 'A' && (c == 'A' || c == 'G')) || (b == 'G' && c == 'A'));
}

// The unfinished codon an intron interrupts: none, one base or two bases. Only
// a T, TA or TG can still become a stop, so other bases collapse to C or CC.
constexpr int PENDING_CLASSES = 6;
const char *const PENDING[PENDING_CLASSES] = {"", "T", "C", "TA", "TG", "CC"};

struct Segments {
    Open intergenic;
    array<Open, 3> first;                 // exon entered at a start codon
    array<Open, 3> later;                 // exon entered at an acceptor
    // Intron by frame, donor position mod 3 and pending codon.
    array<Open, 3 * 3 * PENDING_CLASSES> intron;

    static int intron_index(int frame, int donor_mod3, int pending) {
        return (frame * 3 + donor_mod3) * PENDING_CLASSES + pending;
    }
    Segments() {
        intergenic.state = 0;
        intergenic.mature = MIN_INTER - 2;
        for (int f = 0; f < 3; ++f) {
            first[f].state = later[f].state = 1 + f;
            first[f].mature = MIN_SINGLE + 1;
            later[f].mature = MIN_EXON + 2;
        }
        for (size_t i = 0; i < intron.size(); ++i) {
            intron[i].state = 4 + static_cast<int>(i / (3 * PENDING_CLASSES));
            intron[i].mature = MIN_INTRON - 2;
        }
    }
    template <class Visit> void each(Visit &&visit) {
        visit(intergenic);
        for (auto &open : first) visit(open);
        for (auto &open : later) visit(open);
        for (auto &open : intron) visit(open);
    }
};

class Records {
public:
    uint32_t add(uint32_t parent, int start, int state) {
        if (records_.size() >= NO_RECORD) throw runtime_error("Too many segments in one search");
        records_.push_back({parent, start, static_cast<int8_t>(state)});
        return static_cast<uint32_t>(records_.size() - 1);
    }
    const Record &operator[](uint32_t index) const { return records_[index]; }
    // Keep only records reachable from live paths. Parents precede children,
    // so one forward pass renumbers them.
    void collect(Segments &segments) {
        if (records_.size() < next_collection_) return;
        vector<uint32_t> remap(records_.size(), NO_RECORD);
        segments.each([&](Open &open) {
            open.visit_all([&](const Path &path) {
                for (uint32_t r = path.record; r != NO_RECORD && remap[r] == NO_RECORD; r = records_[r].parent)
                    remap[r] = 0;
            });
        });
        uint32_t kept = 0;
        for (size_t i = 0; i < records_.size(); ++i) {
            if (remap[i] == NO_RECORD) continue;
            Record record = records_[i];
            if (record.parent != NO_RECORD) record.parent = remap[record.parent];
            records_[kept] = record;
            remap[i] = kept++;
        }
        records_.resize(kept);
        segments.each([&](Open &open) { open.visit_all([&](Path &path) { path.record = remap[path.record]; }); });
        next_collection_ = max<size_t>(MIN_COLLECTION, 2 * records_.size());
    }
private:
    static constexpr size_t MIN_COLLECTION = size_t(1) << 20;
    vector<Record> records_;
    size_t next_collection_ = MIN_COLLECTION;
};

// New segments of one kind opened at the current base.
struct Opening {
    Open *target = nullptr;
    vector<Path> paths;  // parent record until committed
    double emission = NEG_INF;
};

template <class InputAt>
vector<LocalPathResult> search(int left, int right, int run_start, InputAt &&input_at, int K,
                               bool start_scores) {
    if (left < 0 || right < left || run_start > left)
        throw runtime_error("Invalid search window");
    Records records;
    Segments segments;
    {
        const ModelInputs inputs = input_at(left);
        const uint32_t root = records.add(NO_RECORD, left, 0);
        segments.intergenic.young.push_back({run_start, {{0.0 + inputs.emit[left][0], root}}});
    }
    vector<Opening> openings;
    openings.reserve(8);  // at most 8 openings per base; pointers into it must stay valid
    for (int p = left + 1; p <= right; ++p) {
        const ModelInputs inputs = input_at(p);
        const auto &seq = inputs.seq;
        const int length = static_cast<int>(seq.size());
        const auto base = [&](int i) { return i >= 0 && i < length ? char(toupper(seq[i])) : 'N'; };
        const auto emission_of = [&](int state) { return emission(p, state, inputs); };
        segments.each([&](Open &open) { open.promote(p, K); });
        if (p >= 4 && is_stop(base(p - 4), base(p - 3), base(p - 2))) {
            const int frame = (p - 4) % 3;
            segments.first[frame].end_older(p, 5);
            segments.later[frame].end_older(p, 5);
        }

        openings.clear();
        const auto open = [&](Open &target, double emission) -> vector<Path> * {
            if (emission <= NEG_INF) return nullptr;
            openings.push_back({&target, {}, emission});
            return &openings.back().paths;
        };
        const auto offer = [](vector<Path> *paths, const Path &from, double transition) {
            if (paths && transition > NEG_INF) paths->push_back({from.score + transition, from.record});
        };

        // E -> N at a stop codon.
        if (p >= 2 && is_stop(base(p - 2), base(p - 1), base(p))) {
            const int frame = (p - 2) % 3;
            if (!segments.first[frame].empty() || !segments.later[frame].empty())
                if (auto *paths = open(segments.intergenic, emission_of(0))) {
                    const double stop = inputs.stop_score[p - 2];
                    segments.first[frame].visit(p, 1, [&](const Path &path, int age) {
                        offer(paths, path, age > MIN_SINGLE ? stop : SHORT_SINGLE_EXON);
                    });
                    segments.later[frame].visit(p, 0, [&](const Path &path, int) { offer(paths, path, stop); });
                }
        }
        // N -> E at a start codon inside the window.
        if (p - 2 >= left && base(p - 2) == 'A' && base(p - 1) == 'T' && base(p) == 'G') {
            const int frame = (p - 2) % 3;
            if (auto *paths = open(segments.first[frame], emission_of(1 + frame))) {
                const double start = p < 25 ? 1.0 : inputs.atg_score[p - 2];
                segments.intergenic.visit(p, p < MIN_INTER ? 2 : MIN_INTER - 2,
                    [&](const Path &path, int) { offer(paths, path, start); });
            }
        }
        // E -> I at a donor; the intron remembers the codon it interrupts.
        if (base(p - 1) == 'G' && base(p) == 'T') {
            const double donor = inputs.gt_score[p - 1];
            for (int frame = 0; frame < 3; ++frame) {
                if (segments.first[frame].empty() && segments.later[frame].empty()) continue;
                const int pending_bases = ((p - 1 - frame) % 3 + 3) % 3;
                int pending = 0;
                if (pending_bases == 1) pending = base(p - 2) == 'T' ? 1 : 2;
                if (pending_bases == 2)
                    pending = base(p - 3) != 'T' ? 5 : base(p - 2) == 'A' ? 3 : base(p - 2) == 'G' ? 4 : 5;
                Open &target = segments.intron[Segments::intron_index(frame, p % 3, pending)];
                if (auto *paths = open(target, emission_of(4 + frame))) {
                    segments.first[frame].visit(p, 2, [&](const Path &path, int) { offer(paths, path, donor); });
                    segments.later[frame].visit(p, MIN_EXON + 2,
                        [&](const Path &path, int) { offer(paths, path, donor); });
                }
            }
        }
        // I -> E at an acceptor.
        if (base(p - 1) == 'A' && base(p) == 'G') {
            const double acceptor = inputs.ag_score[p - 1];
            array<vector<Path> *, 3> into{};
            for (int frame = 0; frame < 3; ++frame)
                for (int donor_mod3 = 0; donor_mod3 < 3; ++donor_mod3)
                    for (int pending = 0; pending < PENDING_CLASSES; ++pending) {
                        const Open &intron = segments.intron[Segments::intron_index(frame, donor_mod3, pending)];
                        if (intron.old.empty()) continue;
                        // Intron length (age + 2) moves the frame.
                        const int age_mod3 = ((p - donor_mod3) % 3 + 3) % 3;
                        const int next = (frame + age_mod3 + 2) % 3;
                        string codon = PENDING[pending];
                        if (!codon.empty()) {
                            for (int i = 1; codon.size() < 3; ++i) codon.push_back(base(p + i));
                            if (is_stop(codon[0], codon[1], codon[2])) continue;
                        }
                        if (!into[next]) into[next] = open(segments.later[next], emission_of(1 + next));
                        if (!into[next]) continue;
                        intron.visit(p, intron.mature, [&](const Path &path, int) {
                            offer(into[next], path, acceptor);
                        });
                    }
        }

        segments.intergenic.advance(emission_of(0));
        for (int frame = 0; frame < 3; ++frame) {
            const double exon = emission_of(1 + frame);
            segments.first[frame].advance(exon);
            segments.later[frame].advance(exon);
        }
        for (auto &intron : segments.intron)
            if (!intron.empty()) intron.advance(emission_of(intron.state));

        for (auto &opening : openings) {
            if (opening.paths.empty()) continue;
            keep_best(opening.paths, K);
            for (auto &path : opening.paths) {
                path.score += opening.emission;
                path.record = records.add(path.record, p, opening.target->state);
            }
            opening.target->young.push_back({p, std::move(opening.paths)});
        }
        records.collect(segments);
    }

    vector<Path> finals;
    segments.intergenic.visit_all([&](const Path &path) { finals.push_back(path); });
    keep_best(finals, K);

    vector<LocalPathResult> results;
    const ModelInputs last = input_at(right);
    for (const auto &path : finals) {
        vector<int> starts;
        vector<int8_t> states;
        for (uint32_t r = path.record; r != NO_RECORD; r = records[r].parent) {
            starts.push_back(records[r].start);
            states.push_back(records[r].state);
        }
        reverse(starts.begin(), starts.end());
        reverse(states.begin(), states.end());
        LocalPathResult result;
        result.score = path.score;
        if (start_scores)
            for (size_t i = 1; i < states.size(); ++i)
                if (states[i - 1] == 0 && is_exon(states[i]))
                    result.start_scores.push_back(last.atg_score[codon_start_0based(starts[i])]);
        result.path = StatePath(std::move(starts), std::move(states), right - left + 1);
        results.push_back(std::move(result));
    }
    return results;
}
} // namespace

vector<LocalPathResult> search_paths(int left, int right, int run_start, const ModelInputs &inputs, int k) {
    return search(left, right, run_start, [&](int) { return inputs; }, k, true);
}

StatePath decode_global(const ScoreSource &source) {
    ScoreCursor cursor(source);
    auto paths = search(0, source.length() - 1, 0, [&](int p) { return cursor.at(p); }, 1, false);
    if (paths.empty()) throw runtime_error("No path ends in N");
    return std::move(paths[0].path);
}
