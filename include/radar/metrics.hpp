#pragma once

#include "radar/chain.hpp"
#include "radar/config.hpp"

#include <cstddef>
#include <limits>
#include <vector>

namespace radar {

struct TargetTrackScore {
    std::size_t target_index = 0;
    double range_rmse_m = 0.0;
    double velocity_rmse_mps = 0.0;
    double time_to_confirm_s = std::numeric_limits<double>::quiet_NaN();
    std::size_t track_breaks = 0;
    std::size_t assigned_samples = 0;
};

struct TrackQualityReport {
    std::vector<TargetTrackScore> targets;
    double range_rmse_m = 0.0;
    double velocity_rmse_mps = 0.0;
    std::size_t false_confirmed_tracks = 0;
    std::size_t confirmed_tracks = 0;
};

/// Assigns each confirmed track to the nearest truth target and scores the run.
[[nodiscard]] TrackQualityReport evaluate_track_quality(const Scenario& scenario, const SimulationResult& result);

}  // namespace radar
