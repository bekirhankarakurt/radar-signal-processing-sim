#include "radar/chain.hpp"
#include "radar/clutter_map.hpp"
#include "radar/monte_carlo.hpp"
#include "radar/random.hpp"
#include "test_helpers.hpp"
#include "test_framework.hpp"

#include <cmath>

using namespace radar;

namespace {

/// Exponential noise whose mean depends on the cell but not on time.
RealMatrix noise_over(const RealMatrix& mean, Xoshiro256& rng) {
    RealMatrix m(mean.rows(), mean.cols());
    for (std::size_t i = 0; i < m.size(); ++i) {
        m.data()[i] = mean.data()[i] * rng.exponential();
    }
    return m;
}

/// Unit background with a 30 dB step at row `edge`.
RealMatrix clutter_step(std::size_t rows, std::size_t cols, std::size_t edge) {
    RealMatrix mean(rows, cols, 1.0);
    for (std::size_t r = edge; r < rows; ++r) {
        for (std::size_t d = 0; d < cols; ++d) {
            mean(r, d) = 1000.0;
        }
    }
    return mean;
}

void warm_up(ClutterMapCfar& det, const RealMatrix& mean, std::size_t cpis, Xoshiro256& rng) {
    for (std::size_t i = 0; i < cpis; ++i) {
        CHECK(det.detect(noise_over(mean, rng)).tested_cells == 0);
    }
}

}  // namespace

TEST(clutter_map_alpha_limits) {
    // No update yet: a plain mean of W maps, i.e. CA-CFAR with N = W.
    CHECK_NEAR(clutter_map_alpha(0.1, 10, 0, 1e-6) / ca_cfar_alpha(10, 1e-6), 1.0, 1e-9);
    // gain = 1 keeps only the previous map: CA-CFAR with N = 1.
    CHECK_NEAR(clutter_map_alpha(1.0, 10, 3, 1e-3) / 999.0, 1.0, 1e-9);
    // A very slow map with a long warm-up tends to the known-background threshold.
    CHECK_NEAR(clutter_map_alpha(1e-4, 100000, 5, 1e-6), -std::log(1e-6), 0.01);
    CHECK(clutter_map_alpha(0.2, 10, 500, 1e-6) > clutter_map_alpha(0.05, 10, 500, 1e-6));
}

TEST(clutter_map_alpha_inverts_the_pfa_product) {
    constexpr std::size_t kWarmup = 8;
    for (const double gain : {0.02, 0.1, 0.5}) {
        for (const std::size_t updates : {0U, 1U, 7U, 60U, 2000U}) {
            for (const double pfa : {1e-2, 1e-6}) {
                const double alpha = clutter_map_alpha(gain, kWarmup, updates, pfa);
                // Independent evaluation: a plain product over the explicit weights.
                double product = 1.0;
                double weight_sum = 0.0;
                for (std::size_t j = 0; j < updates; ++j) {
                    const double a = gain * std::pow(1.0 - gain, static_cast<double>(j));
                    product /= 1.0 + alpha * a;
                    weight_sum += a;
                }
                const double oldest = std::pow(1.0 - gain, static_cast<double>(updates)) / 8.0;
                product /= std::pow(1.0 + alpha * oldest, 8.0);
                weight_sum += 8.0 * oldest;
                CHECK_NEAR(weight_sum, 1.0, 1e-9);
                CHECK_NEAR(product / pfa, 1.0, 1e-9);
                CHECK_NEAR(clutter_map_pfa(gain, kWarmup, updates, alpha) / pfa, 1.0, 1e-9);
            }
        }
    }
}

TEST(clutter_map_rejects_bad_parameters) {
    CHECK_THROWS(clutter_map_alpha(0.0, 10, 0, 1e-3));
    CHECK_THROWS(clutter_map_alpha(1.1, 10, 0, 1e-3));
    CHECK_THROWS(clutter_map_alpha(std::nan(""), 10, 0, 1e-3));
    CHECK_THROWS(clutter_map_alpha(0.1, 0, 0, 1e-3));
    CHECK_THROWS(clutter_map_alpha(0.1, 10, 0, 0.0));
    CHECK_THROWS(clutter_map_alpha(0.1, 10, 0, 1.0));
    CHECK_THROWS(ClutterMapCfar(0.1, 0, 1e-3));
    ClutterMapCfar det(0.1, 2, 1e-3);
    CHECK_THROWS(det.detect(RealMatrix()));
    static_cast<void>(det.detect(RealMatrix(4, 8, 1.0)));
    CHECK_THROWS(det.detect(RealMatrix(8, 4, 1.0)));
    CHECK_THROWS(CfarDetector(CfarType::ClutterMap, {2, 1, 8, 3}, 1e-3));
}

TEST(warm_up_tests_nothing_then_averages_exponentially) {
    ClutterMapCfar det(0.25, 3, 1e-3);
    for (const double level : {1.0, 2.0, 6.0}) {
        CHECK(det.warming_up());
        CHECK_NEAR(det.alpha(), 0.0, 0.0);
        RealMatrix map(4, 5, level);
        const CfarResult r = det.detect(map);
        CHECK(r.tested_cells == 0);
        CHECK(r.detection_count == 0);
        CHECK_NEAR(r.noise_estimate(0, 0), 0.0, 0.0);
    }
    CHECK(!det.warming_up());
    CHECK_NEAR(det.alpha() / ca_cfar_alpha(3, 1e-3), 1.0, 1e-9);

    RealMatrix map(4, 5, 7.0);
    map(0, 0) = 1e6;  // edge cells are tested too
    const CfarResult r = det.detect(map);
    CHECK(r.tested_cells == 20);
    CHECK(r.detection_count == 1);
    CHECK(r.detections(0, 0) == 1);
    CHECK_NEAR(r.noise_estimate(0, 0), 3.0, 1e-12);       // mean of 1, 2, 6: excludes the map under test
    CHECK_NEAR(det.background()(1, 1), 4.0, 1e-12);       // 0.75 * 3 + 0.25 * 7
}

TEST(clutter_map_false_alarm_rate_matches_design) {
    // Within one CPI the cells are independent, so the false-alarm count is binomial. The rate is
    // checked per CPI because later CPIs reuse the same background and are correlated with it.
    constexpr double kPfa = 1e-2;
    constexpr std::size_t kWarmup = 6;
    constexpr double kGain = 0.2;
    RealMatrix mean(400, 500);
    for (std::size_t i = 0; i < mean.size(); ++i) {
        mean.data()[i] = std::pow(10.0, static_cast<double>(i % 5));  // 0 to 40 dB
    }
    Xoshiro256 rng(4242);
    ClutterMapCfar det(kGain, kWarmup, kPfa);
    warm_up(det, mean, kWarmup, rng);
    const auto cells = static_cast<double>(mean.size());
    const double se = std::sqrt(kPfa * (1.0 - kPfa) / cells);
    for (std::size_t cpi = 0; cpi < 30; ++cpi) {
        const CfarResult r = det.detect(noise_over(mean, rng));
        CHECK(r.tested_cells == mean.size());
        // Right after the warm-up, during the transient and in the steady state.
        if (cpi == 0 || cpi == 4 || cpi == 29) {
            CHECK_NEAR(static_cast<double>(r.detection_count) / cells, kPfa, 5.0 * se);
        }
    }
}

TEST(clutter_map_detects_beside_a_clutter_edge) {
    constexpr std::size_t kEdge = 40;
    constexpr std::size_t kCols = 512;
    constexpr double kPfa = 1e-2;
    const RealMatrix mean = clutter_step(80, kCols, kEdge);
    const CfarWindow window{2, 1, 6, 2};
    Xoshiro256 rng(77);
    ClutterMapCfar det(0.05, 32, kPfa);
    warm_up(det, mean, 32, rng);

    RealMatrix map = noise_over(mean, rng);
    map(kEdge - 4, 100) = 100.0;  // 20 dB over the noise, 10 dB below the adjacent clutter
    const CfarResult temporal = det.detect(map);
    const CfarResult spatial = CfarDetector(CfarType::CellAveraging, window, kPfa).detect(map);
    CHECK(temporal.detections(kEdge - 4, 100) == 1);
    CHECK(spatial.detections(kEdge - 4, 100) == 0);  // clutter in the training window masks it

    // First clutter rows: the spatial window reaches into the quiet side and its threshold is too low.
    const std::size_t rows = window.guard_range + window.train_range;
    std::size_t temporal_hits = 0;
    std::size_t spatial_hits = 0;
    for (std::size_t r = kEdge; r < kEdge + rows; ++r) {
        for (std::size_t d = 0; d < kCols; ++d) {
            temporal_hits += temporal.detections(r, d);
            spatial_hits += spatial.detections(r, d);
        }
    }
    const double expected = kPfa * static_cast<double>(rows * kCols);
    const double sigma = std::sqrt(expected * (1.0 - kPfa));
    CHECK_NEAR(static_cast<double>(temporal_hits), expected, 5.0 * sigma);
    CHECK(static_cast<double>(spatial_hits) > expected + 5.0 * sigma);
}

TEST(a_target_that_stays_in_one_cell_masks_itself) {
    constexpr double kGain = 0.05;
    constexpr double kPower = 1000.0;
    ClutterMapCfar det(kGain, 20, 1e-6);
    for (int i = 0; i < 20; ++i) {
        static_cast<void>(det.detect(RealMatrix(8, 64, 1.0)));
    }
    for (std::size_t cpi = 0; cpi < 40; ++cpi) {
        RealMatrix map(8, 64, 1.0);
        map(2, 5) = kPower;    // stationary
        map(5, cpi) = kPower;  // enters a new cell every CPI
        const double alpha = det.alpha();
        const CfarResult r = det.detect(map);
        // The echo has leaked into its own background with weight 1 - (1 - gain)^cpi.
        const double background = 1.0 + (kPower - 1.0) * (1.0 - std::pow(1.0 - kGain, static_cast<double>(cpi)));
        CHECK_NEAR(r.noise_estimate(2, 5), background, 1e-6);
        CHECK((r.detections(2, 5) == 1) == (kPower > alpha * background));
        if (cpi == 0) {
            CHECK(r.detections(2, 5) == 1);
        } else if (cpi >= 3) {
            CHECK(r.detections(2, 5) == 0);
        }
        CHECK(r.detections(5, cpi) == 1);
    }
}

TEST(a_target_present_during_warm_up_is_never_detected) {
    ClutterMapCfar det(0.1, 10, 1e-3);
    RealMatrix map(4, 8, 1.0);
    map(1, 3) = 1e4;
    for (int i = 0; i < 40; ++i) {
        CHECK(det.detect(map).detection_count == 0);
    }
}

TEST(clutter_map_runs_in_the_processing_chain) {
    Scenario s = testing::small_scenario();
    s.clutter.enabled = true;
    s.clutter.max_range_m = 1500.0;
    s.processing.cfar = CfarType::ClutterMap;
    s.processing.clutter_map_warmup = 8;
    s.cpis = 13;
    s.cpi_interval_s = 1.0;
    Target t;
    t.range_m = 2500.0;
    t.velocity_mps = 100.0;  // 2.7 range bins per CPI
    s.targets = {t};
    s.validate();
    StageTimer timer;
    const SimulationResult r = run_simulation(s, timer);
    CHECK(r.cpis.size() == s.cpis);
    for (std::size_t cpi = 0; cpi < r.cpis.size(); ++cpi) {
        const auto& result = r.cpis[cpi];
        if (cpi < s.processing.clutter_map_warmup) {
            CHECK(result.cfar.tested_cells == 0);
            CHECK(result.detections.empty());
            continue;
        }
        CHECK(result.cfar.tested_cells == result.rd_map.size());
        const double range = t.range_m - t.velocity_mps * s.cpi_start_s(cpi);
        bool found = false;
        for (const auto& d : result.detections) {
            found = found || std::abs(d.range_m - range) <= s.radar.range_resolution_m();
        }
        CHECK(found);
    }
}

TEST(clutter_map_needs_state_across_cpis) {
    Scenario s = testing::small_scenario();
    s.processing.cfar = CfarType::ClutterMap;
    s.cpis = 20;
    const SignalModel model(s);
    const ProcessingChain chain(s);
    CHECK_THROWS(chain.process(model.generate(0), 0, nullptr));
    CHECK_THROWS(chain.cfar());
    StageTimer timer;
    CHECK_THROWS(run_monte_carlo(s, timer));
}

TEST_MAIN()
