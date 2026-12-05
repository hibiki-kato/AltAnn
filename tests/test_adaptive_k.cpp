#include "../src/altann.hpp"

namespace {
void require(bool condition, const string &message) {
    if (!condition) throw runtime_error(message);
}
}

int main() {
    try {
        const AdaptiveK rule;  // default 5,20,0.1,40
        const int exons[] = {1, 2, 3, 5, 10, 15};
        const int expected[] = {5, 8, 10, 15, 35, 40};
        for (int i = 0; i < 6; ++i) require(rule.budget(exons[i]) == expected[i], "default budget");
        require(rule.budget(1000000) == 40, "cap");
        require(parse_adaptive_k("5,20,0.1,40").budget(10) == 35, "parsed default");
        require(parse_adaptive_k("2,0,1e308,40").budget(1000) == 2, "zero scale");
        require(parse_adaptive_k("2,1e308,0,40").budget(1000) == 2, "zero rate");
        require(parse_adaptive_k("2,1,1e308,40").budget(2) == 40, "huge rate");
        require(parse_adaptive_k("100,0,0,40").budget(1) == 40, "base above cap");
        for (const string bad : {"0,20,0.1,40", "5,-1,0.1,40", "5,nan,0.1,40", "5,20,inf,40",
                                 "5,20,0.1,40,", "5,20,0.1", "5,20,0.1,4.5", "5,20,0.1,0", "5,20,0.1x,40"}) {
            bool failed = false;
            try { parse_adaptive_k(bad); } catch (const runtime_error &) { failed = true; }
            require(failed, "rejects " + bad);
        }
        cout << "Adaptive K examples, clipping and invalid parameters verified\n";
    } catch (const exception &error) {
        cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
