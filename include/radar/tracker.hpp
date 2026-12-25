#pragma once

#include "radar/clustering.hpp"
#include "radar/config.hpp"
#include "radar/kalman.hpp"

#include <cstdint>
#include <string_view>
#include <vector>

namespace radar {

enum class TrackStatus : std::uint8_t { Tentative, Confirmed, Deleted };

struct Track {
    std::size_t id = 0;
    TrackStatus status = TrackStatus::Tentative;
    double range_m = 0.0;
    double velocity_mps = 0.0;  ///< Positive when closing.
    double snr_db = 0.0;
    std::size_t hits = 0;
    std::size_t misses = 0;
    std::size_t first_cpi = 0;
    std::size_t last_cpi = 0;
    std::vector<bool> history;  ///< Hit/miss record for the M-of-N rule, newest last.
    std::size_t samples = 0;    ///< CPIs the track has been alive, hits and misses.
    double hit_ratio = 0.0;
    double mean_nis = 0.0;
    double range_sigma_m = 0.0;
    double velocity_sigma_mps = 0.0;
    double manoeuvre_prob = 0.0;
    FilterVec state{};
    FilterCov covariance{};
};

/// One live-track sample after a CPI update, used for truth-referenced metrics.
struct TrackSnapshot {
    std::size_t cpi = 0;
    std::size_t id = 0;
    TrackStatus status = TrackStatus::Tentative;
    double range_m = 0.0;
    double velocity_mps = 0.0;
};

/// Track-before-display list: nearest-neighbour association with range and velocity
/// gates, alpha-beta, Kalman or IMM smoothing, M-of-N confirmation and miss-count deletion.
/// Only confirmed tracks are meant for display.
class Tracker {
public:
    Tracker(const TrackerParameters& params, double revisit_s, double range_bin_m = 1.0,
            double velocity_bin_mps = 1.0);

    void update(const std::vector<Detection>& detections, std::size_t cpi);

    [[nodiscard]] const std::vector<Track>& tracks() const noexcept { return tracks_; }
    [[nodiscard]] std::vector<Track> confirmed() const;
    [[nodiscard]] const std::vector<TrackSnapshot>& history() const noexcept { return history_; }

private:
    void update_alpha_beta(const std::vector<Detection>& detections, std::size_t cpi);
    void update_stochastic(const std::vector<Detection>& detections, std::size_t cpi);
    void apply_confirmation();
    void record_history(std::size_t cpi);
    [[nodiscard]] double step_dt(std::size_t cpi);

    TrackerParameters params_;
    double dt_;
    double range_sigma_m_;
    double velocity_sigma_mps_;
    FilterNoise quiet_noise_{};
    FilterNoise manoeuvre_noise_{};
    std::vector<Track> tracks_;
    std::vector<TrackSnapshot> history_;
    std::vector<CvFilter> cv_;
    std::vector<ImmFilter> imm_;
    std::size_t next_id_ = 1;
    std::size_t last_cpi_ = 0;
    bool have_cpi_ = false;
};

[[nodiscard]] std::string_view to_string(TrackStatus status) noexcept;

}  // namespace radar
