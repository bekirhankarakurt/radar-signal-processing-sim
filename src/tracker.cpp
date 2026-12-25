#include "radar/tracker.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <tuple>

namespace radar {
namespace {

void refresh_quality(Track& track) {
    track.hit_ratio = track.samples > 0 ? static_cast<double>(track.hits) / static_cast<double>(track.samples) : 0.0;
    track.range_sigma_m = track.covariance[0] > 0.0 ? std::sqrt(track.covariance[0]) : 0.0;
    track.velocity_sigma_mps = track.covariance[4] > 0.0 ? std::sqrt(track.covariance[4]) : 0.0;
}

void confirm_tracks(std::vector<Track>& tracks, const TrackerParameters& params) {
    for (auto& t : tracks) {
        if (t.status == TrackStatus::Deleted) {
            continue;
        }
        if (t.history.size() > params.confirm_window) {
            t.history.erase(t.history.begin());
        }
        const auto recent_hits = static_cast<std::size_t>(std::count(t.history.begin(), t.history.end(), true));
        if (t.status == TrackStatus::Tentative) {
            if (recent_hits >= params.confirm_hits) {
                t.status = TrackStatus::Confirmed;
            } else if (t.history.size() >= params.confirm_window ||
                       recent_hits + (params.confirm_window - t.history.size()) < params.confirm_hits) {
                t.status = TrackStatus::Deleted;
            }
        } else if (t.misses >= params.max_misses) {
            t.status = TrackStatus::Deleted;
        }
    }
}

}  // namespace

Tracker::Tracker(const TrackerParameters& params, double revisit_s, double range_bin_m, double velocity_bin_mps)
    : params_(params), dt_(revisit_s) {
    const double bin_r = range_bin_m > 0.0 ? range_bin_m : 1.0;
    const double bin_v = velocity_bin_mps > 0.0 ? velocity_bin_mps : 1.0;
    range_sigma_m_ = params.range_sigma_m > 0.0 ? params.range_sigma_m : bin_r / std::sqrt(12.0);
    velocity_sigma_mps_ = params.velocity_sigma_mps > 0.0 ? params.velocity_sigma_mps : bin_v / std::sqrt(12.0);
    quiet_noise_ = {range_sigma_m_ * range_sigma_m_, velocity_sigma_mps_ * velocity_sigma_mps_,
                    params.process_accel_mps2};
    manoeuvre_noise_ = {range_sigma_m_ * range_sigma_m_, velocity_sigma_mps_ * velocity_sigma_mps_,
                        params.process_accel_manoeuvre_mps2};
}

double Tracker::step_dt(std::size_t cpi) {
    double dt = dt_;
    if (have_cpi_ && cpi > last_cpi_) {
        dt = dt_ * static_cast<double>(cpi - last_cpi_);
    }
    last_cpi_ = cpi;
    have_cpi_ = true;
    return dt;
}

void Tracker::record_history(std::size_t cpi) {
    for (const auto& t : tracks_) {
        if (t.status == TrackStatus::Deleted) {
            continue;
        }
        history_.push_back({cpi, t.id, t.status, t.range_m, t.velocity_mps});
    }
}

void Tracker::apply_confirmation() { confirm_tracks(tracks_, params_); }

void Tracker::update(const std::vector<Detection>& detections, std::size_t cpi) {
    if (params_.filter == TrackerFilter::AlphaBeta) {
        update_alpha_beta(detections, cpi);
    } else {
        update_stochastic(detections, cpi);
    }
    record_history(cpi);
}

void Tracker::update_alpha_beta(const std::vector<Detection>& detections, std::size_t cpi) {
    // Predict: closing velocity is positive, so range decreases.
    std::vector<double> predicted(tracks_.size());
    for (std::size_t i = 0; i < tracks_.size(); ++i) {
        predicted[i] = tracks_[i].range_m - tracks_[i].velocity_mps * dt_;
    }

    // Global nearest neighbour: all gated pairs sorted by normalised distance, assigned greedily.
    std::vector<std::tuple<double, std::size_t, std::size_t>> pairs;
    for (std::size_t i = 0; i < tracks_.size(); ++i) {
        if (tracks_[i].status == TrackStatus::Deleted) {
            continue;
        }
        for (std::size_t j = 0; j < detections.size(); ++j) {
            const double dr = (detections[j].range_m - predicted[i]) / params_.range_gate_m;
            const double dv = (detections[j].velocity_mps - tracks_[i].velocity_mps) / params_.velocity_gate_mps;
            if (std::abs(dr) <= 1.0 && std::abs(dv) <= 1.0) {
                pairs.emplace_back(dr * dr + dv * dv, i, j);
            }
        }
    }
    std::sort(pairs.begin(), pairs.end());
    std::vector<bool> track_used(tracks_.size(), false);
    std::vector<bool> det_used(detections.size(), false);
    for (const auto& [cost, i, j] : pairs) {
        if (track_used[i] || det_used[j]) {
            continue;
        }
        track_used[i] = true;
        det_used[j] = true;
        auto& t = tracks_[i];
        const auto& d = detections[j];
        t.range_m = predicted[i] + params_.alpha * (d.range_m - predicted[i]);
        t.velocity_mps += params_.beta * (d.velocity_mps - t.velocity_mps);
        t.snr_db = d.snr_db;
        ++t.hits;
        t.misses = 0;
        t.last_cpi = cpi;
        t.history.push_back(true);
        ++t.samples;
        t.hit_ratio = static_cast<double>(t.hits) / static_cast<double>(t.samples);
    }

    for (std::size_t i = 0; i < tracks_.size(); ++i) {
        auto& t = tracks_[i];
        if (t.status == TrackStatus::Deleted || track_used[i]) {
            continue;
        }
        t.range_m = predicted[i];
        ++t.misses;
        t.history.push_back(false);
        ++t.samples;
        t.hit_ratio = t.samples > 0 ? static_cast<double>(t.hits) / static_cast<double>(t.samples) : 0.0;
    }

    apply_confirmation();

    for (std::size_t j = 0; j < detections.size(); ++j) {
        if (det_used[j]) {
            continue;
        }
        Track t;
        t.id = next_id_++;
        t.range_m = detections[j].range_m;
        t.velocity_mps = detections[j].velocity_mps;
        t.snr_db = detections[j].snr_db;
        t.hits = 1;
        t.samples = 1;
        t.hit_ratio = 1.0;
        t.first_cpi = cpi;
        t.last_cpi = cpi;
        t.history.push_back(true);
        if (params_.confirm_hits <= 1) {
            t.status = TrackStatus::Confirmed;
        }
        tracks_.push_back(std::move(t));
    }

    for (auto& t : tracks_) {
        if (t.status != TrackStatus::Deleted) {
            t.hit_ratio = t.samples > 0 ? static_cast<double>(t.hits) / static_cast<double>(t.samples) : 0.0;
        }
    }
    have_cpi_ = true;
    last_cpi_ = cpi;
}

void Tracker::update_stochastic(const std::vector<Detection>& detections, std::size_t cpi) {
    const double dt = step_dt(cpi);
    const bool imm = params_.filter == TrackerFilter::Imm;
    if (cv_.size() < tracks_.size()) {
        cv_.resize(tracks_.size());
    }
    if (imm_.size() < tracks_.size()) {
        imm_.resize(tracks_.size());
    }

    std::vector<double> predicted_range(tracks_.size());
    std::vector<double> predicted_velocity(tracks_.size());
    for (std::size_t i = 0; i < tracks_.size(); ++i) {
        if (tracks_[i].status == TrackStatus::Deleted) {
            predicted_range[i] = tracks_[i].range_m;
            predicted_velocity[i] = tracks_[i].velocity_mps;
            continue;
        }
        if (imm) {
            predict_imm(imm_[i], dt, params_.process_accel_mps2, params_.process_accel_manoeuvre_mps2,
                        params_.imm_switch);
            predicted_range[i] = imm_[i].x[0];
            predicted_velocity[i] = imm_[i].x[1];
        } else {
            predict_cv(cv_[i], dt, params_.process_accel_mps2);
            predicted_range[i] = cv_[i].x[0];
            predicted_velocity[i] = cv_[i].x[1];
        }
    }

    const double gate2 = params_.gate_sigma * params_.gate_sigma;
    std::vector<std::tuple<double, std::size_t, std::size_t>> pairs;
    for (std::size_t i = 0; i < tracks_.size(); ++i) {
        if (tracks_[i].status == TrackStatus::Deleted) {
            continue;
        }
        for (std::size_t j = 0; j < detections.size(); ++j) {
            const double dr = detections[j].range_m - predicted_range[i];
            const double dv = detections[j].velocity_mps - predicted_velocity[i];
            if (std::abs(dr) > params_.range_gate_m || std::abs(dv) > params_.velocity_gate_mps) {
                continue;
            }
            const double nis = imm ? nis_imm(imm_[i], detections[j].range_m, detections[j].velocity_mps, quiet_noise_)
                                   : nis_cv(cv_[i], detections[j].range_m, detections[j].velocity_mps, quiet_noise_);
            if (nis <= gate2) {
                pairs.emplace_back(nis, i, j);
            }
        }
    }
    std::sort(pairs.begin(), pairs.end());
    std::vector<bool> track_used(tracks_.size(), false);
    std::vector<bool> det_used(detections.size(), false);
    for (const auto& [cost, i, j] : pairs) {
        if (track_used[i] || det_used[j]) {
            continue;
        }
        track_used[i] = true;
        det_used[j] = true;
        auto& t = tracks_[i];
        const auto& d = detections[j];
        const double nis = imm ? update_imm(imm_[i], d.range_m, d.velocity_mps, quiet_noise_, manoeuvre_noise_)
                               : update_cv(cv_[i], d.range_m, d.velocity_mps, quiet_noise_);
        t.range_m = imm ? imm_[i].x[0] : cv_[i].x[0];
        t.velocity_mps = imm ? imm_[i].x[1] : cv_[i].x[1];
        t.state = imm ? imm_[i].x : cv_[i].x;
        t.covariance = imm ? imm_[i].p : cv_[i].p;
        t.manoeuvre_prob = imm ? imm_[i].mu[1] : 0.0;
        t.snr_db = d.snr_db;
        ++t.hits;
        ++t.samples;
        t.misses = 0;
        t.last_cpi = cpi;
        t.history.push_back(true);
        const double prev = t.mean_nis * static_cast<double>(t.hits - 1);
        t.mean_nis = (prev + nis) / static_cast<double>(t.hits);
        refresh_quality(t);
    }

    for (std::size_t i = 0; i < tracks_.size(); ++i) {
        auto& t = tracks_[i];
        if (t.status == TrackStatus::Deleted || track_used[i]) {
            continue;
        }
        if (imm) {
            coast_imm(imm_[i]);
            t.range_m = imm_[i].x[0];
            t.velocity_mps = imm_[i].x[1];
            t.state = imm_[i].x;
            t.covariance = imm_[i].p;
            t.manoeuvre_prob = imm_[i].mu[1];
        } else {
            t.range_m = cv_[i].x[0];
            t.velocity_mps = cv_[i].x[1];
            t.state = cv_[i].x;
            t.covariance = cv_[i].p;
        }
        ++t.misses;
        ++t.samples;
        t.history.push_back(false);
        refresh_quality(t);
    }

    apply_confirmation();

    for (std::size_t j = 0; j < detections.size(); ++j) {
        if (det_used[j]) {
            continue;
        }
        Track t;
        t.id = next_id_++;
        t.range_m = detections[j].range_m;
        t.velocity_mps = detections[j].velocity_mps;
        t.snr_db = detections[j].snr_db;
        t.hits = 1;
        t.samples = 1;
        t.hit_ratio = 1.0;
        t.first_cpi = cpi;
        t.last_cpi = cpi;
        t.history.push_back(true);
        if (params_.confirm_hits <= 1) {
            t.status = TrackStatus::Confirmed;
        }
        if (imm) {
            ImmFilter filter;
            init_imm(filter, t.range_m, t.velocity_mps, quiet_noise_, manoeuvre_noise_);
            t.state = filter.x;
            t.covariance = filter.p;
            t.manoeuvre_prob = filter.mu[1];
            imm_.push_back(filter);
            cv_.push_back({});
        } else {
            CvFilter filter;
            init_cv(filter, t.range_m, t.velocity_mps, quiet_noise_);
            t.state = filter.x;
            t.covariance = filter.p;
            cv_.push_back(filter);
            imm_.push_back({});
        }
        refresh_quality(t);
        tracks_.push_back(std::move(t));
    }
}

std::vector<Track> Tracker::confirmed() const {
    std::vector<Track> out;
    std::copy_if(tracks_.begin(), tracks_.end(), std::back_inserter(out),
                 [](const Track& t) { return t.status == TrackStatus::Confirmed; });
    return out;
}

std::string_view to_string(TrackStatus status) noexcept {
    switch (status) {
        case TrackStatus::Tentative:
            return "tentative";
        case TrackStatus::Confirmed:
            return "confirmed";
        case TrackStatus::Deleted:
            return "deleted";
    }
    return "unknown";
}

}  // namespace radar
