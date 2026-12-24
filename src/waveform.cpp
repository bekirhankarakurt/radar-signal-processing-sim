#include "radar/waveform.hpp"

#include "radar/complex_math.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace radar {
namespace {

struct BarkerCode {
    std::size_t length;
    std::array<int, 13> chips;
};

/// Standard binary Barker sequences. Shorter codes occupy the leading chips; the tail is unused.
constexpr std::array<BarkerCode, 7> kBarkerCodes{{
    {2, {1, -1}},
    {3, {1, 1, -1}},
    {4, {1, 1, -1, 1}},
    {5, {1, 1, 1, -1, 1}},
    {7, {1, 1, 1, -1, -1, 1, -1}},
    {11, {1, 1, 1, -1, -1, -1, 1, -1, -1, 1, -1}},
    {13, {1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1}},
}};

const BarkerCode* find_barker(std::size_t length) noexcept {
    for (const BarkerCode& code : kBarkerCodes) {
        if (code.length == length) {
            return &code;
        }
    }
    return nullptr;
}

[[noreturn]] void bad_barker_length() {
    throw std::invalid_argument("Barker length must be 2, 3, 4, 5, 7, 11 or 13");
}

/// Chip containing time t, for t inside the pulse.
///
/// A sample instant that falls on a chip boundary can round to just below it, which would repeat the
/// previous chip. The tolerance of 1e-9 chip puts such a sample in the chip it starts.
std::size_t chip_index(double t, std::size_t length, double pulse_width_s) noexcept {
    const double position = t * static_cast<double>(length) / pulse_width_s;
    return std::min(static_cast<std::size_t>(position + 1e-9), length - 1);
}

void require_p4_length(std::size_t length) {
    if (length < 2) {
        throw std::invalid_argument("P4 length must be at least 2");
    }
}

/// Chip m of a P4 code. The phase is reduced modulo 2 pi in integers, so long codes keep full precision.
Complex p4_chip(std::size_t m, std::size_t length) noexcept {
    const std::size_t numerator = (m * (length - m)) % (2 * length);
    return cis(-kPi * static_cast<double>(numerator) / static_cast<double>(length));
}

}  // namespace

Complex lfm_sample(double t, double bandwidth_hz, double pulse_width_s) noexcept {
    if (t < 0.0 || t >= pulse_width_s) {
        return {0.0, 0.0};
    }
    const double k = bandwidth_hz / pulse_width_s;
    const double tc = t - 0.5 * pulse_width_s;
    return cis(kPi * k * tc * tc);
}

ComplexVector make_lfm_chirp(double bandwidth_hz, double pulse_width_s, double sample_rate_hz) {
    if (bandwidth_hz <= 0.0 || pulse_width_s <= 0.0 || sample_rate_hz <= 0.0) {
        throw std::invalid_argument("chirp parameters must be positive");
    }
    const auto samples = static_cast<std::size_t>(std::llround(pulse_width_s * sample_rate_hz));
    if (samples == 0) {
        throw std::invalid_argument("pulse shorter than one sample");
    }
    ComplexVector chirp(samples);
    for (std::size_t n = 0; n < samples; ++n) {
        chirp[n] = lfm_sample(static_cast<double>(n) / sample_rate_hz, bandwidth_hz, pulse_width_s);
    }
    return chirp;
}

bool is_barker_length(std::size_t length) noexcept { return find_barker(length) != nullptr; }

std::vector<int> barker_code(std::size_t length) {
    const BarkerCode* code = find_barker(length);
    if (code == nullptr) {
        bad_barker_length();
    }
    std::vector<int> chips(code->length);
    for (std::size_t i = 0; i < code->length; ++i) {
        chips[i] = code->chips[i];
    }
    return chips;
}

Complex barker_sample(double t, std::size_t length, double pulse_width_s) {
    if (t < 0.0 || t >= pulse_width_s) {
        return {0.0, 0.0};
    }
    const BarkerCode* code = find_barker(length);
    if (code == nullptr) {
        bad_barker_length();
    }
    return {static_cast<double>(code->chips[chip_index(t, length, pulse_width_s)]), 0.0};
}

ComplexVector make_barker_pulse(std::size_t length, double pulse_width_s, double sample_rate_hz) {
    if (pulse_width_s <= 0.0 || sample_rate_hz <= 0.0) {
        throw std::invalid_argument("barker pulse parameters must be positive");
    }
    if (!is_barker_length(length)) {
        bad_barker_length();
    }
    const auto samples = static_cast<std::size_t>(std::llround(pulse_width_s * sample_rate_hz));
    if (samples == 0) {
        throw std::invalid_argument("pulse shorter than one sample");
    }
    ComplexVector pulse(samples);
    for (std::size_t n = 0; n < samples; ++n) {
        pulse[n] = barker_sample(static_cast<double>(n) / sample_rate_hz, length, pulse_width_s);
    }
    return pulse;
}

ComplexVector p4_code(std::size_t length) {
    require_p4_length(length);
    ComplexVector chips(length);
    for (std::size_t m = 0; m < length; ++m) {
        chips[m] = p4_chip(m, length);
    }
    return chips;
}

Complex p4_sample(double t, std::size_t length, double pulse_width_s) {
    if (t < 0.0 || t >= pulse_width_s) {
        return {0.0, 0.0};
    }
    require_p4_length(length);
    return p4_chip(chip_index(t, length, pulse_width_s), length);
}

ComplexVector make_p4_pulse(std::size_t length, double pulse_width_s, double sample_rate_hz) {
    if (pulse_width_s <= 0.0 || sample_rate_hz <= 0.0) {
        throw std::invalid_argument("P4 pulse parameters must be positive");
    }
    require_p4_length(length);
    const auto samples = static_cast<std::size_t>(std::llround(pulse_width_s * sample_rate_hz));
    if (samples == 0) {
        throw std::invalid_argument("pulse shorter than one sample");
    }
    ComplexVector pulse(samples);
    for (std::size_t n = 0; n < samples; ++n) {
        pulse[n] = p4_sample(static_cast<double>(n) / sample_rate_hz, length, pulse_width_s);
    }
    return pulse;
}

Complex transmit_sample(double t, const RadarParameters& radar) {
    switch (radar.waveform) {
        case WaveformType::Barker:
            return barker_sample(t, radar.barker_length, radar.pulse_width_s);
        case WaveformType::P4:
            return p4_sample(t, radar.p4_length, radar.pulse_width_s);
        case WaveformType::Lfm:
            return lfm_sample(t, radar.bandwidth_hz, radar.pulse_width_s);
    }
    throw std::invalid_argument("unknown waveform");
}

ComplexVector make_transmit_pulse(const RadarParameters& radar) {
    switch (radar.waveform) {
        case WaveformType::Barker:
            return make_barker_pulse(radar.barker_length, radar.pulse_width_s, radar.sample_rate_hz);
        case WaveformType::P4:
            return make_p4_pulse(radar.p4_length, radar.pulse_width_s, radar.sample_rate_hz);
        case WaveformType::Lfm:
            return make_lfm_chirp(radar.bandwidth_hz, radar.pulse_width_s, radar.sample_rate_hz);
    }
    throw std::invalid_argument("unknown waveform");
}

}  // namespace radar
