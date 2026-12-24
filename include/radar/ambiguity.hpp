#pragma once

#include "radar/types.hpp"

#include <cstddef>

namespace radar {

/// Largest delay x Doppler grid that ambiguity_function() computes (4M cells).
inline constexpr std::size_t kMaxAmbiguityCells = std::size_t{1} << 22U;

/// Normalised ambiguity function |chi|^2 on a delay x Doppler grid, with peak 1 at the origin.
struct AmbiguitySurface {
    RealMatrix magnitude_squared;  ///< Rows are delays, columns are Doppler shifts, both ascending.
    double delay_step_s = 0.0;
    double doppler_step_hz = 0.0;
    std::size_t zero_delay_row = 0;
    std::size_t zero_doppler_col = 0;

    [[nodiscard]] double delay_s(std::size_t row) const noexcept {
        return (static_cast<double>(row) - static_cast<double>(zero_delay_row)) * delay_step_s;
    }
    [[nodiscard]] double doppler_hz(std::size_t col) const noexcept {
        return (static_cast<double>(col) - static_cast<double>(zero_doppler_col)) * doppler_step_hz;
    }
};

/// Matched-filter response of `pulse` to a copy of itself shifted by a Doppler frequency:
///
///   chi(l, f) = (1 / E) sum_n s[n] exp(j 2 pi f n / fs) conj(s[n - l]),   E = sum_n |s[n]|^2
///
/// Delays cover every overlap, l = -(S - 1) .. S - 1 samples for a pulse of S samples. Doppler covers
/// [-max_doppler_hz, max_doppler_hz] in `doppler_bins` evenly spaced columns, zero included.
///
/// Throws std::invalid_argument for an empty, zero-energy or non-finite pulse, a non-positive sample
/// rate, max_doppler_hz outside (0, fs / 2], an even or smaller than 3 bin count, or a grid above
/// kMaxAmbiguityCells.
[[nodiscard]] AmbiguitySurface ambiguity_function(const ComplexVector& pulse, double sample_rate_hz,
                                                  double max_doppler_hz, std::size_t doppler_bins);

}  // namespace radar
