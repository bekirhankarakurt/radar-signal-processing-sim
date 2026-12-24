#include "radar/cfar.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace radar {
namespace {

/// Copies the training cells around (r, d) into `cells` (size = training_cells()).
void gather_training(const RealMatrix& map, const CfarWindow& w, std::size_t r, std::size_t d, RealVector& cells) {
    const std::size_t cols = map.cols();
    const std::size_t hr = w.guard_range + w.train_range;
    const std::size_t hd = w.guard_doppler + w.train_doppler;
    std::size_t k = 0;
    for (std::size_t rr = r - hr; rr <= r + hr; ++rr) {
        const double* row = map.row(rr);
        const bool guard_row = rr + w.guard_range >= r && rr <= r + w.guard_range;
        for (std::size_t off = 0; off <= 2 * hd; ++off) {
            if (guard_row && off + w.guard_doppler >= hd && off <= hd + w.guard_doppler) {
                continue;
            }
            cells[k++] = row[(d + cols + off - hd) % cols];
        }
    }
}

/// log(S(T)) for S(T) = sum_{k=0}^{M-1} C(M-1+k, k) (2+T)^{-k}, summed in log space.
double log_binomial_series(std::size_t half_cells, double log_two_plus_t) noexcept {
    double log_term = 0.0;
    double log_sum = 0.0;
    for (std::size_t k = 1; k < half_cells; ++k) {
        log_term += std::log(static_cast<double>(half_cells + k - 1)) - std::log(static_cast<double>(k)) -
                    log_two_plus_t;
        if (log_term > log_sum) {
            log_sum = log_term + std::log1p(std::exp(log_sum - log_term));
        } else {
            log_sum += std::log1p(std::exp(log_term - log_sum));
        }
    }
    return log_sum;
}

struct HalfPfa {
    double greatest = 0.0;
    double smallest = 0.0;
};

/// Gandhi and Kassam (1988): T = alpha/M multiplies the sum of one half.
HalfPfa half_window_pfa(std::size_t half_cells, double alpha) noexcept {
    if (half_cells == 0) {
        return {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
    }
    const auto m = static_cast<double>(half_cells);
    const double t = alpha / m;
    const double log_one = std::log1p(t);
    const double log_two = std::log(2.0 + t);
    const double log_s = log_binomial_series(half_cells, log_two);
    const double log_ratio = log_s + m * (log_one - log_two);
    const double log_first = std::log(2.0) - m * log_one;
    HalfPfa out;
    out.smallest = std::exp(log_first + log_ratio);
    out.greatest = std::exp(log_first) * -std::expm1(log_ratio);
    return out;
}

double goso_alpha(std::size_t training_cells, double pfa, bool greatest) {
    if (training_cells < 2 || training_cells % 2 != 0 || pfa <= 0.0 || pfa >= 1.0) {
        throw std::invalid_argument(greatest ? "invalid GO-CFAR parameters" : "invalid SO-CFAR parameters");
    }
    const std::size_t half = training_cells / 2;
    auto at = [half, greatest](double alpha) {
        const HalfPfa p = half_window_pfa(half, alpha);
        return greatest ? p.greatest : p.smallest;
    };
    double lo = 0.0;
    double hi = 1.0;
    while (at(hi) > pfa) {
        hi *= 2.0;
        if (hi > 1e12) {
            throw std::invalid_argument(greatest ? "GO-CFAR Pfa not reachable with this window"
                                                 : "SO-CFAR Pfa not reachable with this window");
        }
    }
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        (at(mid) > pfa ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

}  // namespace

std::size_t CfarWindow::training_cells() const noexcept {
    const std::size_t outer = (2 * (guard_range + train_range) + 1) * (2 * (guard_doppler + train_doppler) + 1);
    const std::size_t inner = (2 * guard_range + 1) * (2 * guard_doppler + 1);
    return outer - inner;
}

double ca_cfar_alpha(std::size_t training_cells, double pfa) {
    if (training_cells == 0 || pfa <= 0.0 || pfa >= 1.0) {
        throw std::invalid_argument("invalid CA-CFAR parameters");
    }
    const auto n = static_cast<double>(training_cells);
    return n * (std::pow(pfa, -1.0 / n) - 1.0);
}

double os_cfar_pfa(std::size_t training_cells, std::size_t rank, double alpha) noexcept {
    double log_pfa = 0.0;
    for (std::size_t i = 0; i < rank; ++i) {
        const auto ni = static_cast<double>(training_cells - i);
        log_pfa += std::log(ni / (ni + alpha));
    }
    return std::exp(log_pfa);
}

double os_cfar_alpha(std::size_t training_cells, std::size_t rank, double pfa) {
    if (rank == 0 || rank > training_cells || pfa <= 0.0 || pfa >= 1.0) {
        throw std::invalid_argument("invalid OS-CFAR parameters");
    }
    double lo = 0.0;
    double hi = 1.0;
    while (os_cfar_pfa(training_cells, rank, hi) > pfa) {
        hi *= 2.0;
        if (hi > 1e12) {
            throw std::invalid_argument("OS-CFAR Pfa not reachable with this window");
        }
    }
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        (os_cfar_pfa(training_cells, rank, mid) > pfa ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

double go_cfar_pfa(std::size_t half_cells, double alpha) noexcept { return half_window_pfa(half_cells, alpha).greatest; }

double so_cfar_pfa(std::size_t half_cells, double alpha) noexcept { return half_window_pfa(half_cells, alpha).smallest; }

double go_cfar_alpha(std::size_t training_cells, double pfa) { return goso_alpha(training_cells, pfa, true); }

double so_cfar_alpha(std::size_t training_cells, double pfa) { return goso_alpha(training_cells, pfa, false); }

CfarDetector::CfarDetector(CfarType type, const CfarWindow& window, double pfa, double os_rank_fraction)
    : type_(type), window_(window) {
    const std::size_t n = window.training_cells();
    if (n == 0) {
        throw std::invalid_argument("CFAR window has no training cells");
    }
    switch (type) {
        case CfarType::CellAveraging:
            alpha_ = ca_cfar_alpha(n, pfa);
            break;
        case CfarType::OrderedStatistic: {
            const auto k = static_cast<std::size_t>(std::ceil(os_rank_fraction * static_cast<double>(n)));
            rank_ = std::clamp<std::size_t>(k, 1, n);
            alpha_ = os_cfar_alpha(n, rank_, pfa);
            break;
        }
        case CfarType::GreatestOf:
            alpha_ = go_cfar_alpha(n, pfa);
            break;
        case CfarType::SmallestOf:
            alpha_ = so_cfar_alpha(n, pfa);
            break;
        case CfarType::ClutterMap:
            throw std::invalid_argument("clutter-map CFAR has no training window; use ClutterMapCfar");
    }
}

bool CfarDetector::test_cell(const RealMatrix& power_map, std::size_t r, std::size_t d) const {
    const std::size_t hr = window_.guard_range + window_.train_range;
    if (r < hr || r + hr >= power_map.rows() || d >= power_map.cols()) {
        throw std::out_of_range("CFAR test cell too close to the map edge");
    }
    if (type_ == CfarType::CellAveraging || type_ == CfarType::OrderedStatistic) {
        RealVector cells(window_.training_cells());
        gather_training(power_map, window_, r, d, cells);
        double statistic = 0.0;
        if (type_ == CfarType::CellAveraging) {
            for (const double v : cells) {
                statistic += v;
            }
            statistic /= static_cast<double>(cells.size());
        } else {
            const auto kth = cells.begin() + static_cast<std::ptrdiff_t>(rank_ - 1);
            std::nth_element(cells.begin(), kth, cells.end());
            statistic = *kth;
        }
        return power_map(r, d) > alpha_ * statistic;
    }

    const std::size_t hd = window_.guard_doppler + window_.train_doppler;
    const std::size_t cols = power_map.cols();
    double lead = 0.0;
    double lag = 0.0;
    for (std::size_t rr = r - hr; rr <= r + hr; ++rr) {
        const double* row = power_map.row(rr);
        const bool guard_row = rr + window_.guard_range >= r && rr <= r + window_.guard_range;
        for (std::size_t off = 0; off <= 2 * hd; ++off) {
            if (guard_row && off + window_.guard_doppler >= hd && off <= hd + window_.guard_doppler) {
                continue;
            }
            const double value = row[(d + cols + off - hd) % cols];
            // Leading: rows below the CUT, plus the CUT row on the Doppler side below d.
            if (rr < r || (rr == r && off < hd)) {
                lead += value;
            } else {
                lag += value;
            }
        }
    }
    const double half = 0.5 * static_cast<double>(window_.training_cells());
    const double mean_lead = lead / half;
    const double mean_lag = lag / half;
    const double statistic =
        type_ == CfarType::GreatestOf ? std::max(mean_lead, mean_lag) : std::min(mean_lead, mean_lag);
    return power_map(r, d) > alpha_ * statistic;
}

CfarResult CfarDetector::detect(const RealMatrix& power_map) const {
    const std::size_t hr = window_.guard_range + window_.train_range;
    const std::size_t hd = window_.guard_doppler + window_.train_doppler;
    if (power_map.rows() < 2 * hr + 1 || power_map.cols() < 2 * hd + 1) {
        throw std::invalid_argument("CFAR window larger than the map");
    }
    switch (type_) {
        case CfarType::CellAveraging:
            return detect_ca(power_map);
        case CfarType::OrderedStatistic:
            return detect_os(power_map);
        case CfarType::GreatestOf:
        case CfarType::SmallestOf:
            return detect_go_so(power_map);
        case CfarType::ClutterMap:
            break;
    }
    throw std::logic_error("unknown CFAR type");
}

CfarResult CfarDetector::detect_ca(const RealMatrix& map) const {
    const std::size_t rows = map.rows();
    const std::size_t cols = map.cols();
    const std::size_t gr = window_.guard_range;
    const std::size_t gd = window_.guard_doppler;
    const std::size_t hr = gr + window_.train_range;
    const std::size_t hd = gd + window_.train_doppler;
    const std::size_t padded_cols = cols + 2 * hd;

    // Summed-area table over the map padded circularly along Doppler: every
    // rectangle sum is then four look-ups, so the cost per cell is O(1).
    RealMatrix sat(rows + 1, padded_cols + 1, 0.0);
    for (std::size_t r = 0; r < rows; ++r) {
        double row_sum = 0.0;
        const double* in = map.row(r);
        const double* above = sat.row(r);
        double* out = sat.row(r + 1);
        for (std::size_t c = 0; c < padded_cols; ++c) {
            row_sum += in[(c + cols - hd) % cols];
            out[c + 1] = above[c + 1] + row_sum;
        }
    }
    auto rect = [&sat](std::size_t r0, std::size_t r1, std::size_t c0, std::size_t c1) {
        return sat(r1, c1) - sat(r0, c1) - sat(r1, c0) + sat(r0, c0);  // [r0, r1) x [c0, c1)
    };

    CfarResult result;
    result.detections = Matrix<std::uint8_t>(rows, cols, 0);
    result.noise_estimate = RealMatrix(rows, cols, 0.0);
    const auto n = static_cast<double>(window_.training_cells());
    std::size_t hits = 0;
    const auto last_row = static_cast<std::ptrdiff_t>(rows - hr);
#pragma omp parallel for schedule(static) reduction(+ : hits)
    for (auto ri = static_cast<std::ptrdiff_t>(hr); ri < last_row; ++ri) {
        const auto r = static_cast<std::size_t>(ri);
        const double* cut = map.row(r);
        for (std::size_t d = 0; d < cols; ++d) {
            const std::size_t pc = d + hd;  // CUT column in padded coordinates
            const double outer = rect(r - hr, r + hr + 1, pc - hd, pc + hd + 1);
            const double inner = rect(r - gr, r + gr + 1, pc - gd, pc + gd + 1);
            const double noise = std::max(outer - inner, 0.0) / n;
            result.noise_estimate(r, d) = noise;
            if (cut[d] > alpha_ * noise) {
                result.detections(r, d) = 1;
                ++hits;
            }
        }
    }
    result.tested_cells = (rows - 2 * hr) * cols;
    result.detection_count = hits;
    return result;
}

CfarResult CfarDetector::detect_os(const RealMatrix& map) const {
    const std::size_t rows = map.rows();
    const std::size_t cols = map.cols();
    const std::size_t hr = window_.guard_range + window_.train_range;
    const std::size_t n = window_.training_cells();

    // E[x_(k)] for unit-mean exponential noise, used to turn the order statistic into a power estimate.
    double expected_order = 0.0;
    for (std::size_t i = 0; i < rank_; ++i) {
        expected_order += 1.0 / static_cast<double>(n - i);
    }

    CfarResult result;
    result.detections = Matrix<std::uint8_t>(rows, cols, 0);
    result.noise_estimate = RealMatrix(rows, cols, 0.0);
    std::size_t hits = 0;
    const auto last_row = static_cast<std::ptrdiff_t>(rows - hr);
#pragma omp parallel reduction(+ : hits)
    {
        RealVector cells(n);
#pragma omp for schedule(static)
        for (auto ri = static_cast<std::ptrdiff_t>(hr); ri < last_row; ++ri) {
            const auto r = static_cast<std::size_t>(ri);
            for (std::size_t d = 0; d < cols; ++d) {
                gather_training(map, window_, r, d, cells);
                const auto kth = cells.begin() + static_cast<std::ptrdiff_t>(rank_ - 1);
                std::nth_element(cells.begin(), kth, cells.end());
                result.noise_estimate(r, d) = *kth / expected_order;
                if (map(r, d) > alpha_ * *kth) {
                    result.detections(r, d) = 1;
                    ++hits;
                }
            }
        }
    }
    result.tested_cells = (rows - 2 * hr) * cols;
    result.detection_count = hits;
    return result;
}

CfarResult CfarDetector::detect_go_so(const RealMatrix& map) const {
    const std::size_t rows = map.rows();
    const std::size_t cols = map.cols();
    const std::size_t gr = window_.guard_range;
    const std::size_t gd = window_.guard_doppler;
    const std::size_t hr = gr + window_.train_range;
    const std::size_t hd = gd + window_.train_doppler;
    const std::size_t padded_cols = cols + 2 * hd;

    // Same circular-Doppler summed-area table as CA-CFAR. Each half of the
    // window is a handful of rectangles: full rows outside the range guard,
    // the Doppler training cells of the guard rows, and one side of the CUT row.
    RealMatrix sat(rows + 1, padded_cols + 1, 0.0);
    for (std::size_t r = 0; r < rows; ++r) {
        double row_sum = 0.0;
        const double* in = map.row(r);
        const double* above = sat.row(r);
        double* out = sat.row(r + 1);
        for (std::size_t c = 0; c < padded_cols; ++c) {
            row_sum += in[(c + cols - hd) % cols];
            out[c + 1] = above[c + 1] + row_sum;
        }
    }
    auto rect = [&sat](std::size_t r0, std::size_t r1, std::size_t c0, std::size_t c1) {
        return sat(r1, c1) - sat(r0, c1) - sat(r1, c0) + sat(r0, c0);  // [r0, r1) x [c0, c1)
    };

    CfarResult result;
    result.detections = Matrix<std::uint8_t>(rows, cols, 0);
    result.noise_estimate = RealMatrix(rows, cols, 0.0);
    const double half = 0.5 * static_cast<double>(window_.training_cells());
    const bool greatest = type_ == CfarType::GreatestOf;
    std::size_t hits = 0;
    const auto last_row = static_cast<std::ptrdiff_t>(rows - hr);
#pragma omp parallel for schedule(static) reduction(+ : hits)
    for (auto ri = static_cast<std::ptrdiff_t>(hr); ri < last_row; ++ri) {
        const auto r = static_cast<std::size_t>(ri);
        const double* cut = map.row(r);
        for (std::size_t d = 0; d < cols; ++d) {
            const std::size_t pc = d + hd;  // CUT column in padded coordinates
            // Leading: rows r-hr..r-1 plus the CUT-row training cells below d.
            const double lead = rect(r - hr, r - gr, pc - hd, pc + hd + 1) + rect(r - gr, r, pc - hd, pc - gd) +
                                rect(r - gr, r, pc + gd + 1, pc + hd + 1) + rect(r, r + 1, pc - hd, pc - gd);
            // Lagging: rows r+1..r+hr plus the CUT-row training cells above d.
            const double lag = rect(r + 1, r + gr + 1, pc - hd, pc - gd) +
                               rect(r + 1, r + gr + 1, pc + gd + 1, pc + hd + 1) +
                               rect(r + gr + 1, r + hr + 1, pc - hd, pc + hd + 1) +
                               rect(r, r + 1, pc + gd + 1, pc + hd + 1);
            const double mean_lead = std::max(lead, 0.0) / half;
            const double mean_lag = std::max(lag, 0.0) / half;
            // GO is biased high and SO biased low versus the true noise power.
            // The displayed estimate is still the statistic the threshold uses.
            const double noise = greatest ? std::max(mean_lead, mean_lag) : std::min(mean_lead, mean_lag);
            result.noise_estimate(r, d) = noise;
            if (cut[d] > alpha_ * noise) {
                result.detections(r, d) = 1;
                ++hits;
            }
        }
    }
    result.tested_cells = (rows - 2 * hr) * cols;
    result.detection_count = hits;
    return result;
}

}  // namespace radar
