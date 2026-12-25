#include "radar/metrics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>

namespace radar {
namespace {

struct SquaredError {
    double range2 = 0.0;
    double velocity2 = 0.0;
};

}  // namespace

TrackQualityReport evaluate_track_quality(const Scenario& scenario, const SimulationResult& result) {
    TrackQualityReport report;
    report.targets.resize(scenario.targets.size());
    for (std::size_t i = 0; i < scenario.targets.size(); ++i) {
        report.targets[i].target_index = i;
    }

    std::map<std::size_t, std::vector<TrackSnapshot>> by_cpi;
    for (const auto& snap : result.track_history) {
        if (snap.status == TrackStatus::Confirmed) {
            by_cpi[snap.cpi].push_back(snap);
        }
    }

    std::vector<SquaredError> assigned;
    std::set<std::size_t> confirmed_ids;
    std::set<std::size_t> ever_matched;
    std::vector<std::size_t> last_id(scenario.targets.size(), 0);
    std::vector<bool> seen_target(scenario.targets.size(), false);
    std::vector<double> first_confirm(scenario.targets.size(), std::numeric_limits<double>::quiet_NaN());
    std::vector<double> sum_r2(scenario.targets.size(), 0.0);
    std::vector<double> sum_v2(scenario.targets.size(), 0.0);

    for (const auto& [cpi, snaps] : by_cpi) {
        const double time = scenario.cpi_start_s(cpi);
        std::vector<bool> track_taken(snaps.size(), false);
        std::vector<bool> target_taken(scenario.targets.size(), false);
        struct Candidate {
            double dist;
            std::size_t ti;
            std::size_t gi;
        };
        std::vector<Candidate> candidates;
        for (std::size_t ti = 0; ti < snaps.size(); ++ti) {
            confirmed_ids.insert(snaps[ti].id);
            for (std::size_t gi = 0; gi < scenario.targets.size(); ++gi) {
                const double truth_r = target_range_at(scenario.targets[gi], time);
                candidates.push_back({std::abs(snaps[ti].range_m - truth_r), ti, gi});
            }
        }
        std::sort(candidates.begin(), candidates.end(),
                  [](const Candidate& a, const Candidate& b) { return a.dist < b.dist; });
        for (const auto& c : candidates) {
            if (track_taken[c.ti] || target_taken[c.gi]) {
                continue;
            }
            if (c.dist > scenario.tracker.range_gate_m) {
                continue;
            }
            track_taken[c.ti] = true;
            target_taken[c.gi] = true;
            const auto& snap = snaps[c.ti];
            const double truth_r = target_range_at(scenario.targets[c.gi], time);
            const double truth_v = target_velocity_at(scenario.targets[c.gi], time);
            assigned.push_back({(snap.range_m - truth_r) * (snap.range_m - truth_r),
                                (snap.velocity_mps - truth_v) * (snap.velocity_mps - truth_v)});
            ever_matched.insert(snap.id);
            sum_r2[c.gi] += (snap.range_m - truth_r) * (snap.range_m - truth_r);
            sum_v2[c.gi] += (snap.velocity_mps - truth_v) * (snap.velocity_mps - truth_v);
            ++report.targets[c.gi].assigned_samples;
            if (std::isnan(first_confirm[c.gi])) {
                first_confirm[c.gi] = time;
            }
            if (seen_target[c.gi] && last_id[c.gi] != snap.id) {
                ++report.targets[c.gi].track_breaks;
            }
            seen_target[c.gi] = true;
            last_id[c.gi] = snap.id;
        }
    }

    double sum_r2_all = 0.0;
    double sum_v2_all = 0.0;
    for (const auto& a : assigned) {
        sum_r2_all += a.range2;
        sum_v2_all += a.velocity2;
    }
    if (!assigned.empty()) {
        const auto n = static_cast<double>(assigned.size());
        report.range_rmse_m = std::sqrt(sum_r2_all / n);
        report.velocity_rmse_mps = std::sqrt(sum_v2_all / n);
    }
    for (std::size_t i = 0; i < report.targets.size(); ++i) {
        report.targets[i].time_to_confirm_s = first_confirm[i];
        if (report.targets[i].assigned_samples > 0) {
            const auto n = static_cast<double>(report.targets[i].assigned_samples);
            report.targets[i].range_rmse_m = std::sqrt(sum_r2[i] / n);
            report.targets[i].velocity_rmse_mps = std::sqrt(sum_v2[i] / n);
        }
    }
    report.confirmed_tracks = confirmed_ids.size();
    for (const auto id : confirmed_ids) {
        if (ever_matched.count(id) == 0) {
            ++report.false_confirmed_tracks;
        }
    }
    return report;
}

}  // namespace radar
