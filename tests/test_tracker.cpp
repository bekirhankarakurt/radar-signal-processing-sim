#include "radar/kalman.hpp"
#include "radar/metrics.hpp"
#include "radar/random.hpp"
#include "radar/tracker.hpp"
#include "test_framework.hpp"

#include <cmath>

using namespace radar;

namespace {

Detection det(double range, double velocity) {
    Detection d;
    d.range_m = range;
    d.velocity_mps = velocity;
    d.snr_db = 20.0;
    return d;
}

TrackerParameters params() {
    TrackerParameters p;
    p.confirm_hits = 3;
    p.confirm_window = 4;
    p.max_misses = 2;
    p.range_gate_m = 50.0;
    p.velocity_gate_mps = 3.0;
    return p;
}

}  // namespace

TEST(constant_velocity_target_is_confirmed_and_followed) {
    const double dt = 0.5;
    Tracker tracker(params(), dt);
    for (std::size_t k = 0; k < 6; ++k) {
        const double range = 5000.0 - 40.0 * dt * static_cast<double>(k);  // closing at 40 m/s
        tracker.update({det(range, 40.0)}, k);
        if (k == 1) {
            CHECK(tracker.confirmed().empty());
        }
    }
    const auto confirmed = tracker.confirmed();
    CHECK(confirmed.size() == 1);
    CHECK(confirmed[0].hits == 6);
    CHECK_NEAR(confirmed[0].range_m, 5000.0 - 40.0 * dt * 5.0, 1.0);
    CHECK_NEAR(confirmed[0].velocity_mps, 40.0, 1e-9);
    CHECK(confirmed[0].first_cpi == 0);
    CHECK(confirmed[0].last_cpi == 5);
}

TEST(m_of_n_tolerates_one_miss) {
    Tracker tracker(params(), 1.0);
    tracker.update({det(1000.0, 0.0)}, 0);
    tracker.update({}, 1);
    tracker.update({det(1000.0, 0.0)}, 2);
    tracker.update({det(1000.0, 0.0)}, 3);
    CHECK(tracker.confirmed().size() == 1);
}

TEST(isolated_false_alarm_is_dropped) {
    Tracker tracker(params(), 1.0);
    tracker.update({det(1000.0, 0.0)}, 0);
    tracker.update({}, 1);
    tracker.update({}, 2);
    CHECK(tracker.tracks().size() == 1);
    CHECK(tracker.tracks()[0].status == TrackStatus::Deleted);
    CHECK(tracker.confirmed().empty());
}

TEST(confirmed_track_deleted_after_consecutive_misses) {
    Tracker tracker(params(), 1.0);
    for (std::size_t k = 0; k < 3; ++k) {
        tracker.update({det(2000.0, 0.0)}, k);
    }
    CHECK(tracker.confirmed().size() == 1);
    tracker.update({}, 3);
    CHECK(tracker.confirmed().size() == 1);
    tracker.update({}, 4);
    CHECK(tracker.confirmed().empty());
}

TEST(gates_separate_crossing_targets) {
    Tracker tracker(params(), 1.0);
    for (std::size_t k = 0; k < 4; ++k) {
        const double t = static_cast<double>(k);
        tracker.update({det(3000.0 - 10.0 * t, 10.0), det(3010.0 + 20.0 * t, -20.0)}, k);
    }
    CHECK(tracker.confirmed().size() == 2);
    CHECK(to_string(TrackStatus::Confirmed) == "confirmed");
}

TEST(alpha_beta_unchanged) {
    const double dt = 0.5;
    Tracker tracker(params(), dt);
    for (std::size_t k = 0; k < 6; ++k) {
        const double range = 5000.0 - 40.0 * dt * static_cast<double>(k);
        tracker.update({det(range, 40.0)}, k);
    }
    const auto confirmed = tracker.confirmed();
    CHECK(confirmed.size() == 1);
    CHECK(confirmed[0].id == 1);
    CHECK(confirmed[0].hits == 6);
    CHECK_NEAR(confirmed[0].range_m, 5000.0 - 40.0 * dt * 5.0, 1.0);
    CHECK_NEAR(confirmed[0].velocity_mps, 40.0, 1e-9);
    CHECK(confirmed[0].first_cpi == 0);
    CHECK(confirmed[0].last_cpi == 5);
    CHECK(confirmed[0].status == TrackStatus::Confirmed);
}

TEST(kalman_converges_and_covariance_stays_spd) {
    TrackerParameters p = params();
    p.filter = TrackerFilter::Kalman;
    p.range_sigma_m = 6.0;
    p.velocity_sigma_mps = 0.6;
    p.process_accel_mps2 = 1.0;
    p.range_gate_m = 80.0;
    p.velocity_gate_mps = 8.0;
    p.gate_sigma = 8.0;
    const double dt = 0.5;
    Tracker tracker(p, dt);
    double last_var = 1e9;
    for (std::size_t k = 0; k < 16; ++k) {
        const double range = 5000.0 - 40.0 * dt * static_cast<double>(k);
        tracker.update({det(range, 40.0)}, k);
        const auto& t = tracker.tracks().front();
        CHECK(covariance_spd(t.covariance));
        CHECK_NEAR(t.covariance[1], t.covariance[3], 1e-12);
        if (k >= 2) {
            CHECK(t.covariance[0] <= last_var + 1e-9);
        }
        last_var = t.covariance[0];
    }
    const auto confirmed = tracker.confirmed();
    CHECK(confirmed.size() == 1);
    CHECK_NEAR(confirmed[0].range_m, 5000.0 - 40.0 * dt * 15.0, 3.0);
    CHECK_NEAR(confirmed[0].velocity_mps, 40.0, 0.4);
    CHECK(confirmed[0].range_sigma_m > 0.0);
    CHECK(confirmed[0].mean_nis < 5.0);
}

TEST(kalman_coasting_grows_covariance) {
    TrackerParameters p = params();
    p.filter = TrackerFilter::Kalman;
    p.range_sigma_m = 5.0;
    p.velocity_sigma_mps = 0.5;
    p.process_accel_mps2 = 2.0;
    p.max_misses = 4;
    Tracker tracker(p, 0.5);
    for (std::size_t k = 0; k < 6; ++k) {
        tracker.update({det(2000.0 - 10.0 * 0.5 * static_cast<double>(k), 10.0)}, k);
    }
    const double before = tracker.tracks().front().covariance[0];
    tracker.update({}, 6);
    const double after = tracker.tracks().front().covariance[0];
    CHECK(after > before);
    CHECK(covariance_spd(tracker.tracks().front().covariance));
}

TEST(imm_mode_probability_rises_and_beats_quiet_kalman) {
    TrackerParameters quiet = params();
    quiet.filter = TrackerFilter::Kalman;
    quiet.range_sigma_m = 4.0;
    quiet.velocity_sigma_mps = 0.4;
    quiet.process_accel_mps2 = 0.25;
    quiet.range_gate_m = 120.0;
    quiet.velocity_gate_mps = 12.0;
    quiet.gate_sigma = 8.0;
    quiet.confirm_hits = 2;
    quiet.confirm_window = 3;
    TrackerParameters imm = quiet;
    imm.filter = TrackerFilter::Imm;
    imm.process_accel_manoeuvre_mps2 = 8.0;
    imm.imm_switch = 0.1;

    const double dt = 0.5;
    Tracker kalman(quiet, dt);
    Tracker imm_tracker(imm, dt);
    Xoshiro256 rng(21);
    double range = 6000.0;
    double velocity = 20.0;
    double mu_before = 0.0;
    double err_k = 0.0;
    double err_i = 0.0;
    std::size_t manoeuvre_n = 0;
    for (std::size_t k = 0; k < 24; ++k) {
        if (k == 10) {
            mu_before = imm_tracker.tracks().front().manoeuvre_prob;
        }
        const double accel = k >= 10 ? 7.0 : 0.0;
        if (k > 0) {
            range -= velocity * dt + 0.5 * accel * dt * dt;
            velocity += accel * dt;
        }
        const double zr = range + quiet.range_sigma_m * (rng.uniform() + rng.uniform() + rng.uniform() - 1.5);
        const double zv = velocity + quiet.velocity_sigma_mps * (rng.uniform() + rng.uniform() + rng.uniform() - 1.5);
        kalman.update({det(zr, zv)}, k);
        imm_tracker.update({det(zr, zv)}, k);
        if (k >= 12) {
            err_k += std::abs(kalman.tracks().front().velocity_mps - velocity);
            err_i += std::abs(imm_tracker.tracks().front().velocity_mps - velocity);
            ++manoeuvre_n;
        }
    }
    CHECK(imm_tracker.tracks().front().manoeuvre_prob > mu_before);
    CHECK(imm_tracker.tracks().front().manoeuvre_prob > 0.4);
    CHECK(err_i < err_k);
    CHECK(manoeuvre_n > 0);
    CHECK(covariance_spd(imm_tracker.tracks().front().covariance));
}

TEST(track_quality_metrics_hand_made_cases) {
    Scenario s;
    s.cpi_interval_s = 1.0;
    s.tracker.range_gate_m = 50.0;
    Target target;
    target.range_m = 1000.0;
    target.velocity_mps = 10.0;
    s.targets = {target};

    SimulationResult result;
    // CPI 0: confirmed track 1 near truth (1000 m, 10 m/s); false track 2 far away.
    result.track_history.push_back({0, 1, TrackStatus::Confirmed, 1002.0, 10.5});
    result.track_history.push_back({0, 2, TrackStatus::Confirmed, 4000.0, 0.0});
    // CPI 1: truth is 990 m; track 1 drops and track 3 continues the target.
    result.track_history.push_back({1, 3, TrackStatus::Confirmed, 991.0, 9.5});
    result.track_history.push_back({1, 2, TrackStatus::Confirmed, 4010.0, 0.0});

    const TrackQualityReport report = evaluate_track_quality(s, result);
    CHECK(report.targets.size() == 1);
    CHECK(report.targets[0].assigned_samples == 2);
    CHECK_NEAR(report.targets[0].range_rmse_m, std::sqrt((4.0 + 1.0) / 2.0), 1e-12);
    CHECK_NEAR(report.targets[0].velocity_rmse_mps, std::sqrt((0.25 + 0.25) / 2.0), 1e-12);
    CHECK_NEAR(report.targets[0].time_to_confirm_s, 0.0, 0.0);
    CHECK(report.targets[0].track_breaks == 1);
    CHECK(report.false_confirmed_tracks == 1);
    CHECK(report.confirmed_tracks == 3);
    CHECK_NEAR(report.range_rmse_m, std::sqrt(2.5), 1e-12);
}

TEST_MAIN()
