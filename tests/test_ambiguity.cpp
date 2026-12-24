#include "radar/ambiguity.hpp"
#include "radar/complex_math.hpp"
#include "radar/output.hpp"
#include "radar/waveform.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

using namespace radar;

namespace {

double magnitude(const AmbiguitySurface& s, std::size_t row, std::size_t col) {
    return std::sqrt(s.magnitude_squared(row, col));
}

/// |sin(count x) / sin(x)|, with the limit `count` where the denominator vanishes.
double dirichlet(double x, std::size_t count) {
    const double denominator = std::sin(x);
    if (std::abs(denominator) < 1e-12) {
        return static_cast<double>(count);
    }
    return std::abs(std::sin(static_cast<double>(count) * x) / denominator);
}

/// Largest |chi| of the zero-Doppler cut away from zero delay (one sample per chip).
double peak_sidelobe(const AmbiguitySurface& s) {
    double side = 0.0;
    for (std::size_t row = 0; row < s.magnitude_squared.rows(); ++row) {
        if (row != s.zero_delay_row) {
            side = std::max(side, magnitude(s, row, s.zero_doppler_col));
        }
    }
    return side;
}

}  // namespace

TEST(grid_axes_cover_the_requested_span) {
    const AmbiguitySurface s = ambiguity_function(p4_code(16), 2e6, 5e5, 11);
    CHECK(s.magnitude_squared.rows() == 31);
    CHECK(s.magnitude_squared.cols() == 11);
    CHECK(s.zero_delay_row == 15);
    CHECK(s.zero_doppler_col == 5);
    CHECK_NEAR(s.delay_s(0), -7.5e-6, 1e-15);
    CHECK_NEAR(s.delay_s(30), 7.5e-6, 1e-15);
    CHECK_NEAR(s.doppler_hz(0), -5e5, 1e-6);
    CHECK_NEAR(s.doppler_hz(5), 0.0, 0.0);
    CHECK_NEAR(s.doppler_hz(10), 5e5, 1e-6);
}

TEST(peak_is_unity_at_the_origin_and_the_surface_is_point_symmetric) {
    const double fs = 10e6;
    for (const ComplexVector& pulse :
         {make_lfm_chirp(5e6, 10e-6, fs), make_barker_pulse(13, 13e-6, fs), make_p4_pulse(50, 10e-6, fs)}) {
        const AmbiguitySurface s = ambiguity_function(pulse, fs, 2e6, 41);
        const std::size_t rows = s.magnitude_squared.rows();
        const std::size_t cols = s.magnitude_squared.cols();
        CHECK_NEAR(s.magnitude_squared(s.zero_delay_row, s.zero_doppler_col), 1.0, 1e-12);
        double largest_elsewhere = 0.0;
        double asymmetry = 0.0;
        for (std::size_t r = 0; r < rows; ++r) {
            for (std::size_t c = 0; c < cols; ++c) {
                if (r != s.zero_delay_row || c != s.zero_doppler_col) {
                    largest_elsewhere = std::max(largest_elsewhere, s.magnitude_squared(r, c));
                }
                const double mirrored = s.magnitude_squared(rows - 1 - r, cols - 1 - c);
                asymmetry = std::max(asymmetry, std::abs(s.magnitude_squared(r, c) - mirrored));
            }
        }
        CHECK(largest_elsewhere < 1.0);
        CHECK_NEAR(asymmetry, 0.0, 1e-12);
    }
}

TEST(zero_delay_cut_of_a_constant_modulus_pulse_is_a_dirichlet_kernel) {
    const double fs = 10e6;
    const ComplexVector pulse = make_p4_pulse(50, 10e-6, fs);
    const AmbiguitySurface s = ambiguity_function(pulse, fs, 1e6, 81);
    for (std::size_t c = 0; c < s.magnitude_squared.cols(); ++c) {
        const double expected =
            dirichlet(kPi * s.doppler_hz(c) / fs, pulse.size()) / static_cast<double>(pulse.size());
        CHECK_NEAR(magnitude(s, s.zero_delay_row, c), expected, 1e-10);
    }
}

TEST(p4_surface_matches_its_closed_form) {
    // At one sample per chip the lag product of a P4 code is a pure tone of l / N cycles per chip:
    // |chi(l, f)| = |sin((N - |l|) x) / sin(x)| / N with x = pi (l / N + f / fs).
    constexpr std::size_t kLength = 64;
    const double fs = 1e6;
    const AmbiguitySurface s = ambiguity_function(p4_code(kLength), fs, 0.5 * fs, 129);
    double worst = 0.0;
    for (std::size_t r = 0; r < s.magnitude_squared.rows(); ++r) {
        const double lag = static_cast<double>(r) - static_cast<double>(s.zero_delay_row);
        const std::size_t overlap = kLength - static_cast<std::size_t>(std::abs(lag));
        for (std::size_t c = 0; c < s.magnitude_squared.cols(); ++c) {
            const double x = kPi * (lag / static_cast<double>(kLength) + s.doppler_hz(c) / fs);
            const double expected = dirichlet(x, overlap) / static_cast<double>(kLength);
            worst = std::max(worst, std::abs(magnitude(s, r, c) - expected));
        }
    }
    CHECK_NEAR(worst, 0.0, 1e-9);
}

TEST(p4_peak_sidelobe_follows_the_square_root_of_the_length) {
    // max |sin(pi k^2 / N) / sin(pi k / N)| tends to 0.4803 sqrt(N).
    for (const std::size_t length : {std::size_t{64}, std::size_t{100}, std::size_t{256}, std::size_t{1000}}) {
        const double n = static_cast<double>(length);
        const double side = peak_sidelobe(ambiguity_function(p4_code(length), 1e6, 1e3, 3));
        CHECK_NEAR(side * std::sqrt(n), 0.4803, 0.005);
    }
    const double p4 = peak_sidelobe(ambiguity_function(p4_code(100), 1e6, 1e3, 3));
    CHECK_NEAR(20.0 * std::log10(p4), -26.32, 0.01);
    const double barker = peak_sidelobe(ambiguity_function(make_barker_pulse(13, 13e-6, 1e6), 1e6, 1e3, 3));
    CHECK_NEAR(barker, 1.0 / 13.0, 1e-12);
}

TEST(lfm_ridge_couples_delay_and_doppler) {
    // The ridge of an up-chirp lies on f = -k tau with height 1 - |tau| / T.
    const double bandwidth = 5e6;
    const double width = 20e-6;
    const double fs = 40e6;
    const double doppler_per_sample = bandwidth / width / fs;  // 6.25 kHz, one Doppler column
    const AmbiguitySurface s =
        ambiguity_function(make_lfm_chirp(bandwidth, width, fs), fs, 100.0 * doppler_per_sample, 201);
    for (const std::size_t lag : {std::size_t{1}, std::size_t{20}, std::size_t{100}}) {
        const double height = 1.0 - static_cast<double>(lag) / (width * fs);
        CHECK_NEAR(magnitude(s, s.zero_delay_row + lag, s.zero_doppler_col - lag), height, 1e-9);
        CHECK_NEAR(magnitude(s, s.zero_delay_row - lag, s.zero_doppler_col + lag), height, 1e-9);
    }
    CHECK(magnitude(s, s.zero_delay_row + 100, s.zero_doppler_col + 100) < 0.1);  // the opposite diagonal is empty
}

TEST(volume_does_not_depend_on_the_waveform) {
    // Over one full Doppler period of M bins, sum |chi|^2 = M for any pulse with M >= S (Parseval per lag).
    const double fs = 1e6;
    constexpr std::size_t kPeriod = 64;
    for (const ComplexVector& pulse :
         {make_barker_pulse(13, 13e-6, fs), p4_code(13), p4_code(40), make_lfm_chirp(5e5, 40e-6, fs)}) {
        const AmbiguitySurface s = ambiguity_function(pulse, fs, 0.5 * fs, kPeriod + 1);
        double volume = 0.0;
        for (std::size_t r = 0; r < s.magnitude_squared.rows(); ++r) {
            for (std::size_t c = 0; c < kPeriod; ++c) {  // the last column repeats the first
                volume += s.magnitude_squared(r, c);
            }
        }
        CHECK_NEAR(volume, static_cast<double>(kPeriod), 1e-9);
    }
}

TEST(amplitude_does_not_change_the_normalised_surface) {
    ComplexVector pulse = p4_code(16);
    const AmbiguitySurface reference = ambiguity_function(pulse, 1e6, 2e5, 9);
    for (auto& z : pulse) {
        z *= Complex{0.0, 250.0};
    }
    const AmbiguitySurface scaled = ambiguity_function(pulse, 1e6, 2e5, 9);
    for (std::size_t i = 0; i < reference.magnitude_squared.size(); ++i) {
        CHECK_NEAR(scaled.magnitude_squared.data()[i], reference.magnitude_squared.data()[i], 1e-12);
    }
}

TEST(single_sample_pulse_has_one_delay) {
    const AmbiguitySurface s = ambiguity_function(ComplexVector{{2.0, 0.0}}, 1e6, 1e5, 3);
    CHECK(s.magnitude_squared.rows() == 1);
    for (std::size_t c = 0; c < 3; ++c) {
        CHECK_NEAR(s.magnitude_squared(0, c), 1.0, 1e-12);
    }
}

TEST(rejects_invalid_requests) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const ComplexVector pulse = p4_code(8);
    CHECK_THROWS(ambiguity_function({}, 1e6, 1e5, 11));
    CHECK_THROWS(ambiguity_function(ComplexVector(8), 1e6, 1e5, 11));
    CHECK_THROWS(ambiguity_function(ComplexVector{{nan, 0.0}}, 1e6, 1e5, 11));
    CHECK_THROWS(ambiguity_function(pulse, 0.0, 1e5, 11));
    CHECK_THROWS(ambiguity_function(pulse, inf, 1e5, 11));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, 0.0, 11));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, -1e5, 11));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, nan, 11));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, 5.1e5, 11));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, 1e5, 0));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, 1e5, 1));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, 1e5, 10));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, 1e5, kMaxAmbiguityCells + 1));
    CHECK_THROWS(ambiguity_function(pulse, 1e6, 1e5, std::numeric_limits<std::size_t>::max()));
}

TEST(writes_the_surface_as_csv) {
    const AmbiguitySurface s = ambiguity_function(make_barker_pulse(2, 2e-6, 1e6), 1e6, 5e5, 3);
    const auto path = std::filesystem::temp_directory_path() / "radar_ambiguity_test.csv";
    write_ambiguity_csv(path, s);
    std::vector<std::string> lines;
    {
        std::ifstream in(path);
        for (std::string line; std::getline(in, line);) {
            lines.push_back(line);
        }
    }
    std::filesystem::remove(path);
    CHECK(lines.size() == 4);
    if (lines.size() == 4) {
        CHECK(lines[0] == "delay_s,-500000,0,500000");
        // One of two chips overlaps: |chi| = 1/2 (-6.02 dB) at every Doppler.
        CHECK(lines[1] == "-1e-06,-6.02,-6.02,-6.02");
        CHECK(lines[2].rfind("0,", 0) == 0);
        CHECK(lines[2].find(",0.00,") != std::string::npos);
        CHECK(lines[3] == "1e-06,-6.02,-6.02,-6.02");
    }
    CHECK_THROWS(write_ambiguity_csv(path / "missing" / "x.csv", s));
}

TEST_MAIN()
