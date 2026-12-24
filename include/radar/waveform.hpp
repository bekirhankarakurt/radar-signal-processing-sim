#pragma once

#include "radar/config.hpp"
#include "radar/types.hpp"

#include <cstddef>
#include <vector>

namespace radar {

/// Baseband linear-FM chirp s(t) = exp(j pi k t^2), t in [-T/2, T/2), k = B / T.
[[nodiscard]] ComplexVector make_lfm_chirp(double bandwidth_hz, double pulse_width_s, double sample_rate_hz);

/// Value of the same chirp at an arbitrary time t relative to the pulse start (0 outside the pulse).
[[nodiscard]] Complex lfm_sample(double t, double bandwidth_hz, double pulse_width_s) noexcept;

/// True for the binary Barker lengths 2, 3, 4, 5, 7, 11 and 13.
[[nodiscard]] bool is_barker_length(std::size_t length) noexcept;

/// Binary Barker code of `length` chips, each entry +1 or -1.
///
/// The aperiodic autocorrelation is N at lag 0 and at most 1 in magnitude at every other lag.
/// Throws std::invalid_argument for any other length.
[[nodiscard]] std::vector<int> barker_code(std::size_t length);

/// Barker sample at time t from the pulse start: code[floor(t / chip)], with chip = pulse_width_s / length.
///
/// Returns 0 outside the pulse. Throws std::invalid_argument when `length` is not a Barker length
/// and t falls inside the pulse.
[[nodiscard]] Complex barker_sample(double t, std::size_t length, double pulse_width_s);

/// Sampled Barker pulse. Same length convention as make_lfm_chirp (round(pulse_width * sample_rate) samples).
///
/// Throws std::invalid_argument for a non-Barker length, a non-positive duration or sample rate,
/// or a pulse shorter than one sample.
[[nodiscard]] ComplexVector make_barker_pulse(std::size_t length, double pulse_width_s, double sample_rate_hz);

/// P4 polyphase code (Lewis and Kretschmer): chip m has phase pi m (m - N) / N, m = 0 .. N - 1.
///
/// Unit modulus. The aperiodic autocorrelation is |sin(pi k^2 / N) / sin(pi k / N)| at lag k, so the
/// peak sidelobe grows as about 0.48 sqrt(N) against a main peak of N. The periodic autocorrelation
/// is zero at every non-zero lag. Throws std::invalid_argument for a length below 2.
[[nodiscard]] ComplexVector p4_code(std::size_t length);

/// P4 sample at time t from the pulse start: the chip that contains t, or 0 outside the pulse.
///
/// Throws std::invalid_argument when `length` is below 2 and t falls inside the pulse.
[[nodiscard]] Complex p4_sample(double t, std::size_t length, double pulse_width_s);

/// Sampled P4 pulse. Same length convention as make_lfm_chirp (round(pulse_width * sample_rate) samples).
///
/// Throws std::invalid_argument for a length below 2, a non-positive duration or sample rate,
/// or a pulse shorter than one sample.
[[nodiscard]] ComplexVector make_p4_pulse(std::size_t length, double pulse_width_s, double sample_rate_hz);

/// Value at time t from the pulse start of the waveform selected by `radar.waveform`.
[[nodiscard]] Complex transmit_sample(double t, const RadarParameters& radar);

/// Transmitted baseband pulse selected by `radar.waveform` (LFM chirp, Barker code or P4 code).
[[nodiscard]] ComplexVector make_transmit_pulse(const RadarParameters& radar);

}  // namespace radar
