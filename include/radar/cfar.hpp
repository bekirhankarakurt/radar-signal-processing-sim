#pragma once

#include "radar/config.hpp"
#include "radar/types.hpp"

#include <cstdint>

namespace radar {

struct CfarWindow {
    std::size_t guard_range = 2;
    std::size_t guard_doppler = 1;
    std::size_t train_range = 8;
    std::size_t train_doppler = 4;

    /// Number of training cells in the 2-D annulus around the cell under test.
    [[nodiscard]] std::size_t training_cells() const noexcept;
};

struct CfarResult {
    Matrix<std::uint8_t> detections;  ///< 1 where the cell exceeded its threshold.
    RealMatrix noise_estimate;        ///< Local interference estimate per cell (0 where untested).
    std::size_t tested_cells = 0;
    std::size_t detection_count = 0;
};

/// CA-CFAR scale factor for square-law detected exponential noise:
/// alpha = N (Pfa^(-1/N) - 1), threshold = alpha * mean.
[[nodiscard]] double ca_cfar_alpha(std::size_t training_cells, double pfa);

/// OS-CFAR scale factor solving Pfa = prod_{i=0}^{k-1} (N - i) / (N - i + alpha), threshold = alpha * x_(k).
[[nodiscard]] double os_cfar_alpha(std::size_t training_cells, std::size_t rank, double pfa);

/// Analytic false-alarm probability of an OS-CFAR for a given scale factor.
[[nodiscard]] double os_cfar_pfa(std::size_t training_cells, std::size_t rank, double alpha) noexcept;

/// Analytic GO-CFAR false-alarm probability for square-law exponential noise.
/// `half_cells` is M = N/2 and `alpha` multiplies the greater half-mean
/// (T = alpha/M multiplies the half-sum; Gandhi and Kassam, 1988).
[[nodiscard]] double go_cfar_pfa(std::size_t half_cells, double alpha) noexcept;

/// Analytic SO-CFAR false-alarm probability. Same arguments as go_cfar_pfa,
/// with `alpha` multiplying the smaller half-mean.
[[nodiscard]] double so_cfar_pfa(std::size_t half_cells, double alpha) noexcept;

/// GO-CFAR scale factor solving go_cfar_pfa(N/2, alpha) = pfa.
/// `training_cells` (N) must be even and at least 2.
[[nodiscard]] double go_cfar_alpha(std::size_t training_cells, double pfa);

/// SO-CFAR scale factor solving so_cfar_pfa(N/2, alpha) = pfa.
/// `training_cells` (N) must be even and at least 2.
[[nodiscard]] double so_cfar_alpha(std::size_t training_cells, double pfa);

/// 2-D CFAR over a range-Doppler power map. The Doppler axis is treated as circular;
/// range cells whose window would leave the map are not tested. CfarType::ClutterMap has no
/// window and is rejected: see ClutterMapCfar.
class CfarDetector {
public:
    CfarDetector(CfarType type, const CfarWindow& window, double pfa, double os_rank_fraction = 0.75);

    [[nodiscard]] CfarResult detect(const RealMatrix& power_map) const;

    /// Decision for a single cell (used by the Monte Carlo engine where only the target cell matters).
    [[nodiscard]] bool test_cell(const RealMatrix& power_map, std::size_t r, std::size_t d) const;

    [[nodiscard]] double alpha() const noexcept { return alpha_; }
    [[nodiscard]] std::size_t os_rank() const noexcept { return rank_; }
    [[nodiscard]] CfarType type() const noexcept { return type_; }
    [[nodiscard]] const CfarWindow& window() const noexcept { return window_; }

private:
    [[nodiscard]] CfarResult detect_ca(const RealMatrix& map) const;
    [[nodiscard]] CfarResult detect_os(const RealMatrix& map) const;
    [[nodiscard]] CfarResult detect_go_so(const RealMatrix& map) const;

    CfarType type_;
    CfarWindow window_;
    std::size_t rank_ = 0;
    double alpha_ = 0.0;
};

}  // namespace radar
