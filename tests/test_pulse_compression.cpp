#include "radar/complex_math.hpp"
#include "radar/pulse_compression.hpp"
#include "radar/waveform.hpp"
#include "test_framework.hpp"

#include <cmath>
#include <cstdlib>
#include <random>
#include <vector>

using namespace radar;

namespace {

constexpr double kBandwidth = 5e6;
constexpr double kPulse = 20e-6;
constexpr double kFs = 40e6;  // 8x oversampled so the main lobe is well resolved

ComplexMatrix single_echo(std::size_t samples, double delay_samples, Complex amplitude) {
    ComplexMatrix cube(1, samples);
    for (std::size_t n = 0; n < samples; ++n) {
        const double t = (static_cast<double>(n) - delay_samples) / kFs;
        cube(0, n) = amplitude * lfm_sample(t, kBandwidth, kPulse);
    }
    return cube;
}

RealVector power_profile(const ComplexMatrix& m) {
    RealVector p(m.cols());
    for (std::size_t n = 0; n < m.cols(); ++n) {
        p[n] = power(m(0, n));
    }
    return p;
}

/// -3 dB width of the main lobe around `peak`, in samples, with linear interpolation.
double half_power_width(const RealVector& p, std::size_t peak) {
    const double half = 0.5 * p[peak];
    std::size_t lo = peak;
    while (lo > 0 && p[lo - 1] > half) {
        --lo;
    }
    std::size_t hi = peak;
    while (hi + 1 < p.size() && p[hi + 1] > half) {
        ++hi;
    }
    const double left = static_cast<double>(lo) - (p[lo] - half) / (p[lo] - p[lo - 1]);
    const double right = static_cast<double>(hi) + (p[hi] - half) / (p[hi] - p[hi + 1]);
    return right - left;
}

double peak_sidelobe_db(const RealVector& p, std::size_t peak) {
    std::size_t lo = peak;
    while (lo > 0 && p[lo - 1] < p[lo]) {
        --lo;
    }
    std::size_t hi = peak;
    while (hi + 1 < p.size() && p[hi + 1] < p[hi]) {
        ++hi;
    }
    double side = 0.0;
    for (std::size_t n = 0; n < p.size(); ++n) {
        if (n < lo || n > hi) {
            side = std::max(side, p[n]);
        }
    }
    return linear_to_db(side / p[peak]);
}

}  // namespace

TEST(peak_position_and_gain_match_theory) {
    const ComplexVector chirp = make_lfm_chirp(kBandwidth, kPulse, kFs);
    const std::size_t samples = 2400;
    const PulseCompressor pc(chirp, {}, samples, samples - chirp.size());
    const ComplexMatrix out = pc.compress(single_echo(samples, 500.0, {1.0, 0.0}));
    const RealVector p = power_profile(out);
    const auto peak = static_cast<std::size_t>(std::max_element(p.begin(), p.end()) - p.begin());
    CHECK(peak == 500);
    // Unit-energy matched filter: peak SNR gain = number of pulse samples (time-bandwidth x oversampling).
    CHECK_NEAR(p[peak], static_cast<double>(chirp.size()), 1e-6 * static_cast<double>(chirp.size()));
    CHECK_NEAR(pc.snr_gain(), static_cast<double>(chirp.size()), 1e-6);
}

TEST(range_resolution_matches_c_over_2b) {
    const ComplexVector chirp = make_lfm_chirp(kBandwidth, kPulse, kFs);
    const std::size_t samples = 2400;
    const PulseCompressor rect(chirp, {}, samples, samples - chirp.size());
    const RealVector p = power_profile(rect.compress(single_echo(samples, 700.0, {1.0, 0.0})));
    // A sinc main lobe has a -3 dB width of 0.886 / B seconds, i.e. 0.886 c / (2B) metres.
    const double width_m = half_power_width(p, 700) * kSpeedOfLight / (2.0 * kFs);
    CHECK_NEAR(width_m, 0.886 * kSpeedOfLight / (2.0 * kBandwidth), 0.05 * 0.886 * kSpeedOfLight / (2.0 * kBandwidth));

    const PulseCompressor taylor(chirp, {WindowType::Taylor, 4, -35.0}, samples, samples - chirp.size());
    const RealVector pt = power_profile(taylor.compress(single_echo(samples, 700.0, {1.0, 0.0})));
    CHECK(half_power_width(pt, 700) > half_power_width(p, 700) * 1.15);  // tapering broadens the main lobe
}

TEST(sidelobes_follow_the_window) {
    const ComplexVector chirp = make_lfm_chirp(kBandwidth, kPulse, kFs);  // TB = 100
    const std::size_t samples = 2400;
    const PulseCompressor rect(chirp, {}, samples, samples - chirp.size());
    const PulseCompressor taylor(chirp, {WindowType::Taylor, 4, -35.0}, samples, samples - chirp.size());
    const auto echo = single_echo(samples, 900.0, {1.0, 0.0});
    CHECK_NEAR(peak_sidelobe_db(power_profile(rect.compress(echo)), 900), -13.3, 0.8);
    CHECK(peak_sidelobe_db(power_profile(taylor.compress(echo)), 900) < -30.0);
}

TEST(white_noise_keeps_unit_variance) {
    const ComplexVector chirp = make_lfm_chirp(kBandwidth, kPulse, kFs);
    const std::size_t samples = 4096;
    const PulseCompressor pc(chirp, {WindowType::Hamming, 4, -35.0}, samples, samples - chirp.size());
    std::mt19937_64 rng(5);
    std::normal_distribution<double> g(0.0, std::sqrt(0.5));
    ComplexMatrix noise(8, samples);
    for (auto& z : noise.data()) {
        z = {g(rng), g(rng)};
    }
    const ComplexMatrix out = pc.compress(noise);
    double mean_power = 0.0;
    for (const auto& z : out.data()) {
        mean_power += power(z);
    }
    mean_power /= static_cast<double>(out.size());
    CHECK_NEAR(mean_power, 1.0, 0.05);
}

TEST(two_targets_two_resolution_cells_apart_are_resolved) {
    const ComplexVector chirp = make_lfm_chirp(kBandwidth, kPulse, kFs);
    const std::size_t samples = 2400;
    const PulseCompressor pc(chirp, {WindowType::Hamming, 4, -35.0}, samples, samples - chirp.size());
    ComplexMatrix cube = single_echo(samples, 600.0, {1.0, 0.0});
    const ComplexMatrix second = single_echo(samples, 616.0, {0.0, 1.0});  // 2 x c/(2B) = 16 samples
    for (std::size_t n = 0; n < samples; ++n) {
        cube(0, n) += second(0, n);
    }
    const RealVector p = power_profile(pc.compress(cube));
    CHECK(p[608] < 0.5 * std::min(p[600], p[616]));
}

TEST(barker_codes_have_ideal_aperiodic_sidelobes) {
    for (const std::size_t length : {std::size_t{2}, std::size_t{3}, std::size_t{4}, std::size_t{5}, std::size_t{7},
                                     std::size_t{11}, std::size_t{13}}) {
        const std::vector<int> code = barker_code(length);
        CHECK(code.size() == length);
        int peak = 0;
        for (const int chip : code) {
            CHECK(chip == 1 || chip == -1);
            peak += chip * chip;
        }
        CHECK(peak == static_cast<int>(length));
        for (std::size_t lag = 1; lag < length; ++lag) {
            int sidelobe = 0;
            for (std::size_t i = 0; i + lag < length; ++i) {
                sidelobe += code[i] * code[i + lag];
            }
            CHECK(std::abs(sidelobe) <= 1);
        }
    }
    CHECK_THROWS(barker_code(0));
    CHECK_THROWS(barker_code(1));
    CHECK_THROWS(barker_code(6));
    CHECK_THROWS(barker_code(8));
    CHECK_THROWS(barker_code(9));
    CHECK_THROWS(barker_code(10));
    CHECK_THROWS(barker_code(12));
    CHECK_THROWS(barker_code(14));
    CHECK_THROWS(make_barker_pulse(13, 0.0, 1e6));
    CHECK_THROWS(make_barker_pulse(9, 13e-6, 1e6));
}

TEST(barker13_compression_gain_and_sidelobes) {
    constexpr std::size_t kLength = 13;
    constexpr double kPulseWidth = 13e-6;
    constexpr double kSampleRate = 1e6;  // one sample per chip
    const std::vector<int> code = barker_code(kLength);
    const ComplexVector pulse = make_barker_pulse(kLength, kPulseWidth, kSampleRate);
    CHECK(pulse.size() == kLength);
    for (std::size_t n = 0; n < kLength; ++n) {
        CHECK_NEAR(pulse[n].real(), static_cast<double>(code[n]), 0.0);
        CHECK_NEAR(pulse[n].imag(), 0.0, 0.0);
    }
    CHECK(power(barker_sample(-1e-9, kLength, kPulseWidth)) == 0.0);
    CHECK(power(barker_sample(kPulseWidth, kLength, kPulseWidth)) == 0.0);

    constexpr std::size_t kSamples = 256;
    constexpr std::size_t kDelay = 40;
    const PulseCompressor pc(pulse, {}, kSamples, kSamples - pulse.size());
    ComplexMatrix cube(1, kSamples);
    for (std::size_t n = 0; n < kSamples; ++n) {
        const double t = (static_cast<double>(n) - static_cast<double>(kDelay)) / kSampleRate;
        cube(0, n) = barker_sample(t, kLength, kPulseWidth);
    }
    const RealVector profile = power_profile(pc.compress(cube));
    const auto peak = static_cast<std::size_t>(std::max_element(profile.begin(), profile.end()) - profile.begin());
    CHECK(peak == kDelay);
    const double gain_db = 10.0 * std::log10(static_cast<double>(kLength));
    CHECK_NEAR(linear_to_db(profile[peak]), gain_db, 0.1);
    CHECK_NEAR(linear_to_db(pc.snr_gain()), gain_db, 0.1);
    CHECK_NEAR(peak_sidelobe_db(profile, peak), 20.0 * std::log10(1.0 / static_cast<double>(kLength)), 0.5);
}

TEST(barker_chips_stay_aligned_when_boundaries_round_down) {
    // 1.1 us at 10 MHz is one sample per chip, but n / fs divided by the chip length rounds below n.
    const std::vector<int> code = barker_code(11);
    const ComplexVector pulse = make_barker_pulse(11, 1.1e-6, 10e6);
    CHECK(pulse.size() == code.size());
    for (std::size_t n = 0; n < std::min(pulse.size(), code.size()); ++n) {
        CHECK_NEAR(pulse[n].real(), static_cast<double>(code[n]), 0.0);
    }
}

TEST(p4_code_has_constant_modulus_and_ideal_periodic_autocorrelation) {
    for (const std::size_t length : {std::size_t{2}, std::size_t{3}, std::size_t{16}, std::size_t{25}, std::size_t{100}}) {
        const ComplexVector code = p4_code(length);
        CHECK(code.size() == length);
        CHECK_NEAR(std::abs(code[0] - Complex{1.0, 0.0}), 0.0, 1e-15);
        for (std::size_t m = 0; m < length; ++m) {
            CHECK_NEAR(std::abs(code[m]), 1.0, 1e-12);
            // Phase pi m (m - N) / N is symmetric about the code centre.
            CHECK_NEAR(std::abs(code[m] - code[(length - m) % length]), 0.0, 1e-12);
        }
        for (std::size_t lag = 1; lag < length; ++lag) {
            Complex periodic{0.0, 0.0};
            for (std::size_t m = 0; m < length; ++m) {
                periodic += code[(m + lag) % length] * std::conj(code[m]);
            }
            CHECK_NEAR(std::abs(periodic), 0.0, 1e-10);
        }
    }
    // N = 4: phases 0, -3 pi / 4, -pi, -3 pi / 4.
    const ComplexVector four = p4_code(4);
    CHECK_NEAR(std::abs(four[1] - cis(-0.75 * kPi)), 0.0, 1e-12);
    CHECK_NEAR(std::abs(four[2] - Complex{-1.0, 0.0}), 0.0, 1e-12);
    CHECK_THROWS(p4_code(0));
    CHECK_THROWS(p4_code(1));
}

TEST(p4_pulse_holds_each_chip_for_its_samples) {
    constexpr std::size_t kLength = 100;
    constexpr double kPulseWidth = 10e-6;
    const ComplexVector code = p4_code(kLength);
    for (const std::size_t per_chip : {std::size_t{1}, std::size_t{3}}) {
        const double fs = 10e6 * static_cast<double>(per_chip);
        const ComplexVector pulse = make_p4_pulse(kLength, kPulseWidth, fs);
        CHECK(pulse.size() == kLength * per_chip);
        for (std::size_t n = 0; n < pulse.size(); ++n) {
            CHECK_NEAR(std::abs(pulse[n] - code[n / per_chip]), 0.0, 1e-12);
        }
    }
    CHECK(power(p4_sample(-1e-9, kLength, kPulseWidth)) == 0.0);
    CHECK(power(p4_sample(kPulseWidth, kLength, kPulseWidth)) == 0.0);
    CHECK_THROWS(p4_sample(0.0, 0, kPulseWidth));
    CHECK_THROWS(make_p4_pulse(1, kPulseWidth, 10e6));
    CHECK_THROWS(make_p4_pulse(kLength, 0.0, 10e6));
    CHECK_THROWS(make_p4_pulse(kLength, kPulseWidth, 0.0));
    CHECK_THROWS(make_p4_pulse(kLength, kPulseWidth, 1e3));
}

TEST(p4_compression_gain_and_sidelobes) {
    constexpr std::size_t kLength = 100;
    constexpr std::size_t kSamples = 512;
    constexpr std::size_t kDelay = 150;
    const ComplexVector pulse = p4_code(kLength);
    const PulseCompressor pc(pulse, {}, kSamples, kSamples - kLength);
    ComplexMatrix cube(1, kSamples);
    std::copy(pulse.begin(), pulse.end(), cube.row(0) + kDelay);
    const RealVector profile = power_profile(pc.compress(cube));
    CHECK_NEAR(profile[kDelay], 100.0, 1e-9);
    // Largest value of |sin(pi k^2 / N) / sin(pi k / N)| / N for N = 100 is -26.32 dB, at k = 6.
    CHECK_NEAR(linear_to_db(profile[kDelay + 6] / profile[kDelay]), -26.32, 0.01);
    CHECK_NEAR(peak_sidelobe_db(profile, kDelay), -26.32, 0.01);
}

TEST(rejects_mismatched_input) {
    const ComplexVector chirp = make_lfm_chirp(kBandwidth, kPulse, kFs);
    const PulseCompressor pc(chirp, {}, 1000, 900);
    CHECK_THROWS(pc.compress(ComplexMatrix(1, 999)));
    CHECK_THROWS(PulseCompressor(chirp, {}, 100, 200));
    CHECK_THROWS(make_lfm_chirp(0.0, kPulse, kFs));
}

TEST_MAIN()
