// Adapted from UniAnn by Aleksey Zimin and contributors. See THIRD_PARTY.md.
#include "altann.hpp"

namespace {
// One signed byte per state retains the traceback; the final path is compact.
using Traceback = vector<array<int8_t, NUM_STATES>>;

StatePath trace_path(const Traceback &traceback, int state) {
    const int length = traceback.size();
    vector<int> starts;
    vector<int8_t> states;
    for (int position = length - 1; position >= 0; --position) {
        if (state < 0 || state >= NUM_STATES) throw runtime_error("Invalid baseline traceback");
        const int previous = position > 0 ? traceback[position][state] : state;
        if (position == 0 || previous != state) {
            starts.push_back(position);
            states.push_back(static_cast<int8_t>(state));
        }
        state = previous;
    }
    reverse(starts.begin(), starts.end());
    reverse(states.begin(), states.end());
    return StatePath(std::move(starts), std::move(states), length);
}
}

Baseline decode_baseline(const ScoreSource &source) {
    const int length = source.length();
    struct Cell { double score; PathMetadata metadata; };
    array<Cell, NUM_STATES> previous{}, current{};
    Traceback traceback(length);
    Baseline result;
    ScoreCursor cursor(source);
    const auto initial = cursor.at(0);
    for (int state = 0; state < NUM_STATES; ++state) {
        previous[state].score = (state == 0 ? 0.0 : NEG_INF) + initial.emit[0][state];
        previous[state].metadata = {is_intron(state) ? 1 : 0,
                                   is_exon(state) ? 1 : 0, state == 0 ? 1 : 0, 0, -1};
        traceback[0][state] = -1;
    }
    result.noncoding_prefix.append(0, previous[0].metadata);
    // Only seven scores are needed at once.
    for (int position = 1; position < length; ++position) {
        const auto inputs = cursor.at(position);
        for (int to = 0; to < NUM_STATES; ++to) {
            double best = -1e18;
            int best_from = -1;
            PathMetadata metadata;
            for (int from = 0; from < NUM_STATES; ++from) {
                const auto transition = evaluate_transition(position, from, to,
                                                           previous[from].metadata, inputs);
                // Preserve finite unreachable-cell arithmetic and strict tie
                // order from UniAnn. Local decoding checks allowed separately.
                const double score = previous[from].score + transition.transition_score
                                     + transition.emission_score;
                if (score > best) {
                    best = score;
                    best_from = from;
                    metadata = transition.next_metadata;
                }
            }
            current[to] = {best, metadata};
            traceback[position][to] = static_cast<int8_t>(best_from);
        }
        previous.swap(current);
        result.noncoding_prefix.append(position, previous[0].metadata);
    }
    int state = 0;
    for (int candidate = 1; candidate < NUM_STATES; ++candidate)
        if (previous[candidate].score > previous[state].score) state = candidate;
    result.states = trace_path(traceback, state);
    return result;
}
