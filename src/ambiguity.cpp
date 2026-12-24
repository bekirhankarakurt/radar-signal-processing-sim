#include "radar/ambiguity.hpp"

#include "radar/complex_math.hpp"
#include "radar/fft.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace radar {

AmbiguitySurface ambiguity_function(const ComplexVector& pulse, double sample_rate_hz, double max_doppler_hz,
                                    std::size_t doppler_bins) {
    const double energy = total_energy(pulse);
    if (!std::isfinite(energy) || energy <= 0.0) {
        throw std::invalid_argument("ambiguity function needs a finite pulse with non-zero energy");
    }
    if (!std::isfinite(sample_rate_hz) || sample_rate_hz <= 0.0) {
        throw std::invalid_argument("ambiguity function sample rate must be positive");
    }
    if (!std::isfinite(max_doppler_hz) || max_doppler_hz <= 0.0 || max_doppler_hz > 0.5 * sample_rate_hz) {
        throw std::invalid_argument("ambiguity function maximum Doppler must be in (0, sample rate / 2]");
    }
    if (doppler_bins < 3 || doppler_bins % 2 == 0) {
        throw std::invalid_argument("ambiguity function needs an odd number of Doppler bins, at least 3");
    }
    const std::size_t samples = pulse.size();
    if (samples > kMaxAmbiguityCells || doppler_bins > kMaxAmbiguityCells / (2 * samples - 1)) {
        throw std::invalid_argument("ambiguity function grid is larger than 4M cells; use fewer Doppler bins");
    }

    AmbiguitySurface surface;
    surface.zero_delay_row = samples - 1;
    surface.zero_doppler_col = doppler_bins / 2;
    surface.delay_step_s = 1.0 / sample_rate_hz;
    surface.doppler_step_hz = max_doppler_hz / static_cast<double>(surface.zero_doppler_col);
    surface.magnitude_squared = RealMatrix(2 * samples - 1, doppler_bins);

    // One FFT correlation per Doppler column. Zero-padding to 2S - 1 or more keeps the lags from wrapping.
    const FftPlan plan(next_power_of_two(2 * samples - 1));
    const std::size_t nfft = plan.size();
    ComplexVector reference(nfft);
    std::copy(pulse.begin(), pulse.end(), reference.begin());
    plan.execute(reference, FftDirection::Forward);

    const double scale = 1.0 / (energy * energy);
    ComplexVector buffer(nfft);
    for (std::size_t col = 0; col < doppler_bins; ++col) {
        const double step = 2.0 * kPi * surface.doppler_hz(col) / sample_rate_hz;
        std::fill(buffer.begin(), buffer.end(), Complex{0.0, 0.0});
        for (std::size_t n = 0; n < samples; ++n) {
            buffer[n] = pulse[n] * cis(step * static_cast<double>(n));
        }
        plan.execute(buffer, FftDirection::Forward);
        for (std::size_t k = 0; k < nfft; ++k) {
            buffer[k] *= std::conj(reference[k]);
        }
        plan.execute(buffer, FftDirection::Inverse);
        for (std::size_t row = 0; row < surface.magnitude_squared.rows(); ++row) {
            // Negative lags sit at the end of the circular correlation.
            const std::size_t index = (row + nfft - surface.zero_delay_row) % nfft;
            surface.magnitude_squared(row, col) = scale * power(buffer[index]);
        }
    }
    return surface;
}

}  // namespace radar
