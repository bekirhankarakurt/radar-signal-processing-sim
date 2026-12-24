#include "radar/clutter_map.hpp"

#include <cmath>
#include <stdexcept>

namespace radar {
namespace {

struct LogSum {
    double value = 0.0;  ///< -log(Pfa) = sum_i log(1 + alpha a_i).
    double slope = 0.0;  ///< Derivative with respect to alpha.
};

LogSum negative_log_pfa(double gain, std::size_t warmup, std::size_t updates, double alpha) noexcept {
    LogSum sum;
    double remaining = 1.0;  // total weight of all CPIs older than the current one
    for (std::size_t j = 0; j < updates; ++j) {
        if (alpha * remaining < 1e-15) {
            break;  // older CPIs no longer change the sum
        }
        const double weight = gain * remaining;
        sum.value += std::log1p(alpha * weight);
        sum.slope += weight / (1.0 + alpha * weight);
        remaining *= 1.0 - gain;
    }
    const auto n = static_cast<double>(warmup);
    const double scaled = alpha * remaining / n;
    sum.value += n * std::log1p(scaled);
    sum.slope += remaining / (1.0 + scaled);
    return sum;
}

}  // namespace

double clutter_map_pfa(double gain, std::size_t warmup, std::size_t updates, double alpha) noexcept {
    return std::exp(-negative_log_pfa(gain, warmup, updates, alpha).value);
}

double clutter_map_alpha(double gain, std::size_t warmup, std::size_t updates, double pfa) {
    const bool valid = gain > 0.0 && gain <= 1.0 && warmup > 0 && pfa > 0.0 && pfa < 1.0;  // false for NaN
    if (!valid) {
        throw std::invalid_argument("invalid clutter-map CFAR parameters");
    }
    // -log(Pfa) is concave in alpha and never exceeds alpha, so Newton's method started at
    // alpha = -log(pfa) approaches the root monotonically from below.
    const double target = -std::log(pfa);
    double alpha = target;
    for (int it = 0; it < 200; ++it) {
        const LogSum sum = negative_log_pfa(gain, warmup, updates, alpha);
        const double step = (target - sum.value) / sum.slope;
        alpha += step;
        if (std::abs(step) <= 1e-13 * alpha) {
            break;
        }
    }
    if (!std::isfinite(alpha)) {
        throw std::invalid_argument("clutter-map CFAR Pfa not reachable with this gain and warm-up");
    }
    return alpha;
}

ClutterMapCfar::ClutterMapCfar(double gain, std::size_t warmup, double pfa) : gain_(gain), warmup_(warmup), pfa_(pfa) {
    // Reject bad parameters now instead of after the warm-up.
    static_cast<void>(clutter_map_alpha(gain, warmup, 0, pfa));
}

double ClutterMapCfar::alpha() const {
    return warming_up() ? 0.0 : clutter_map_alpha(gain_, warmup_, maps_seen_ - warmup_, pfa_);
}

CfarResult ClutterMapCfar::detect(const RealMatrix& power_map) {
    const std::size_t rows = power_map.rows();
    const std::size_t cols = power_map.cols();
    if (power_map.empty()) {
        throw std::invalid_argument("clutter-map CFAR needs a non-empty map");
    }
    if (maps_seen_ == 0) {
        background_ = RealMatrix(rows, cols, 0.0);
    } else if (rows != background_.rows() || cols != background_.cols()) {
        throw std::invalid_argument("clutter-map CFAR: map size changed between CPIs");
    }

    CfarResult result;
    result.detections = Matrix<std::uint8_t>(rows, cols, 0);
    const bool testing = !warming_up();
    const double scale = alpha();
    // Running mean during the warm-up, exponential average afterwards.
    const double weight = testing ? gain_ : 1.0 / static_cast<double>(maps_seen_ + 1);
    if (testing) {
        result.noise_estimate = background_;
        result.tested_cells = power_map.size();
    } else {
        result.noise_estimate = RealMatrix(rows, cols, 0.0);
    }

    std::size_t hits = 0;
    const auto row_count = static_cast<std::ptrdiff_t>(rows);
#pragma omp parallel for schedule(static) reduction(+ : hits)
    for (std::ptrdiff_t ri = 0; ri < row_count; ++ri) {
        const auto r = static_cast<std::size_t>(ri);
        const double* in = power_map.row(r);
        double* mean = background_.row(r);
        for (std::size_t d = 0; d < cols; ++d) {
            if (testing && in[d] > scale * mean[d]) {
                result.detections(r, d) = 1;
                ++hits;
            }
            mean[d] += weight * (in[d] - mean[d]);
        }
    }
    result.detection_count = hits;
    ++maps_seen_;
    return result;
}

}  // namespace radar
