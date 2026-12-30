#include "altann.hpp"

// BASE,SCALE,RATE,CAP; the default 5,20,0.1,40 was fitted on Dmel, human and
// A. thaliana (capped shifted exponential, see docs/algorithm.md).
AdaptiveK parse_adaptive_k(const string &spec) {
    vector<double> values;
    istringstream input(spec);
    string field;
    while (getline(input, field, ',')) {
        size_t used = 0;
        double value = NAN;
        try { value = stod(field, &used); } catch (const exception &) {}
        if (used != field.size() || !isfinite(value) || value < 0)
            throw runtime_error("Adaptive K values must be finite and nonnegative: " + spec);
        values.push_back(value);
    }
    if (values.size() != 4 || spec.back() == ',')
        throw runtime_error("--adaptive-k needs BASE,SCALE,RATE,CAP");
    AdaptiveK rule{values[0], values[1], values[2], static_cast<int>(values[3])};
    if (rule.base < 1 || rule.cap != values[3] || rule.cap < 1 || rule.cap > 32767)
        throw runtime_error("Adaptive K needs BASE >= 1 and an integer CAP from 1 to 32767");
    return rule;
}

int AdaptiveK::budget(size_t exon_count) const {
    if (exon_count < 1) throw runtime_error("Adaptive K requires a nonempty CDS chain");
    if (base >= cap) return cap;
    const long double steps = exon_count - 1;
    long double value = base;
    if (scale > 0 && rate > 0 && steps > 0) {
        // Compare exponents against the cap first, so expm1 cannot overflow.
        const long double remaining = static_cast<long double>(cap) - base;
        const long double limit = log1pl(remaining / scale);
        const long double exponent = static_cast<long double>(rate) * steps;
        if (exponent >= limit) return cap;
        value += static_cast<long double>(scale) * expm1l(exponent);
    }
    if (value >= cap) return cap;
    // Values within floating-point noise of an integer round down to it.
    return max(1, static_cast<int>(ceill(value - 1e-10L)));
}
