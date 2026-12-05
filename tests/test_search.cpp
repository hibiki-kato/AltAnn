// Check the segment search against the plainest exact decoder: K-best Viterbi
// whose states carry the complete path history (PathMetadata), with every
// step taken by evaluate_transition. On random sequences both must return the
// same K paths with bit-identical scores.
#include "altann.hpp"
#include <map>
#include <random>

namespace {
void require(bool condition, const string &message) {
    if (!condition) throw runtime_error(message);
}

struct Inputs {
    vector<char> seq;
    vector<array<float, NUM_STATES>> emit;
    array<vector<double>, 4> site;  // GT, AG, ATG, stop
    ModelInputs view() const {
        const int n = static_cast<int>(seq.size());
        return ModelInputs{{emit.data(), 0, n}, {site[0].data(), 0, n}, {site[1].data(), 0, n},
                           {site[2].data(), 0, n}, {site[3].data(), 0, n}, seq};
    }
};

Inputs random_inputs(mt19937_64 &random, int length) {
    Inputs inputs;
    // AT-rich, so start, stop and splice motifs are frequent.
    const string alphabet = "AAATTTGGC";
    uniform_int_distribution<size_t> letter(0, alphabet.size() - 1);
    uniform_real_distribution<double> unit(0, 1);
    for (int i = 0; i < length; ++i) inputs.seq.push_back(alphabet[letter(random)]);
    for (int i = 0; i < length; ++i) {
        auto &row = inputs.emit.emplace_back();
        row[0] = static_cast<float>(unit(random) - 0.5);
        for (int s = 1; s < 4; ++s)
            row[s] = static_cast<float>(unit(random) < 0.03 ? -1e6 : unit(random));
        row[4] = row[5] = row[6] = static_cast<float>(unit(random) * 0.8);
    }
    for (auto &table : inputs.site) {
        table.assign(length, NEG_INF);
        for (auto &value : table)
            if (unit(random) < 0.8) value = 6 * unit(random) - 3;
    }
    return inputs;
}

using Key = tuple<int, int, int, int, int, int, char, char, int, bool>;
Key key(int state, const PathMetadata &m) {
    return {state, m.intron_len, m.exon_len, m.inter_len, m.exon_from, m.predecessor_state,
            m.coding_suffix[0], m.coding_suffix[1], m.coding_suffix_length, m.coding_started};
}

struct Node { int parent; int8_t state; };
struct Cell { double score; int node; PathMetadata metadata; };

vector<LocalPathResult> reference_search(int left, int right, int run_start, const ModelInputs &inputs, int k) {
    vector<Node> nodes{{-1, 0}};
    map<Key, vector<Cell>> current;
    const PathMetadata initial = intergenic_metadata(left, run_start);
    current[key(0, initial)].push_back({0.0 + inputs.emit[left][0], 0, initial});
    const auto by_score = [](const Cell &a, const Cell &b) { return a.score > b.score; };
    for (int p = left + 1; p <= right; ++p) {
        map<Key, vector<Cell>> next;
        for (const auto &[from_key, cells] : current) {
            const int from = get<0>(from_key);
            for (int to = 0; to < NUM_STATES; ++to) {
                // A gene may not start before the window.
                if (from == 0 && is_exon(to) && p - 2 < left) continue;
                for (const auto &cell : cells) {
                    const auto step = evaluate_transition(p, from, to, cell.metadata, inputs);
                    if (!step.allowed) continue;
                    next[key(to, step.next_metadata)].push_back(
                        {cell.score + step.transition_score + step.emission_score, cell.node, step.next_metadata});
                }
            }
        }
        for (auto &[to_key, cells] : next) {
            sort(cells.begin(), cells.end(), by_score);
            if (static_cast<int>(cells.size()) > k) cells.resize(k);
            for (auto &cell : cells) {
                nodes.push_back({cell.node, static_cast<int8_t>(get<0>(to_key))});
                cell.node = static_cast<int>(nodes.size()) - 1;
            }
        }
        current.swap(next);
    }
    vector<Cell> finals;
    for (const auto &[final_key, cells] : current)
        if (get<0>(final_key) == 0) finals.insert(finals.end(), cells.begin(), cells.end());
    sort(finals.begin(), finals.end(), by_score);
    if (static_cast<int>(finals.size()) > k) finals.resize(k);
    vector<LocalPathResult> results;
    for (const auto &cell : finals) {
        vector<int8_t> states;
        for (int node = cell.node; node > 0; node = nodes[node].parent) states.push_back(nodes[node].state);
        states.push_back(0);
        reverse(states.begin(), states.end());
        vector<int> starts;
        vector<int8_t> runs;
        for (size_t i = 0; i < states.size(); ++i)
            if (i == 0 || states[i] != states[i - 1]) {
                starts.push_back(left + static_cast<int>(i));
                runs.push_back(states[i]);
            }
        results.push_back({StatePath(starts, runs, right - left + 1), cell.score, {}});
    }
    return results;
}

int compare(const vector<LocalPathResult> &expected, const vector<LocalPathResult> &actual, const string &label) {
    require(expected.size() == actual.size(), label + ": path count " + to_string(expected.size()) +
                                                  " vs " + to_string(actual.size()));
    int genes = 0;
    for (size_t i = 0; i < expected.size(); ++i) {
        require(expected[i].score == actual[i].score, label + ": score of path " + to_string(i + 1));
        // Paths with equal scores may come in either order.
        const bool tied = (i > 0 && expected[i - 1].score == expected[i].score) ||
                          (i + 1 < expected.size() && expected[i + 1].score == expected[i].score);
        if (!tied)
            require(expected[i].path.run_starts() == actual[i].path.run_starts() &&
                    expected[i].path.run_states() == actual[i].path.run_states(),
                    label + ": states of path " + to_string(i + 1));
        for (auto state : actual[i].path.run_states()) genes += state == 0 ? 0 : 1;
    }
    return genes;
}
}

int main() {
    try {
        mt19937_64 random(20261205);
        int segments = 0;
        for (int trial = 0; trial < 200; ++trial) {
            const int length = 260 + trial % 5 * 40;
            const auto inputs = random_inputs(random, length);
            const auto view = inputs.view();
            uniform_int_distribution<int> margin(0, 40);
            const int left = trial % 4 == 0 ? 0 : margin(random);
            const int right = length - 2 - margin(random) / 4;
            const int run_start = max(0, left - margin(random));
            for (int k : {1, 4, 16}) {
                const string label = "trial " + to_string(trial) + " K=" + to_string(k);
                const auto expected = reference_search(left, right, run_start, view, k);
                const auto actual = search_paths(left, right, run_start, view, k);
                segments += compare(expected, actual, label);
            }
        }
        require(segments > 100, "random paths should contain genes");
        cout << "segment search matched the full-history Viterbi on 600 random windows ("
             << segments << " non-intergenic segments)\n";
    } catch (const exception &error) {
        cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
