#include "radar/kalman.hpp"

#include "radar/types.hpp"

#include <algorithm>
#include <cmath>

namespace radar {
namespace {

constexpr double kMinProb = 1e-12;

[[nodiscard]] double cov(const FilterCov& p, std::size_t r, std::size_t c) noexcept { return p[r * kFilterDim + c]; }

void set_cov(FilterCov& p, std::size_t r, std::size_t c, double v) noexcept { p[r * kFilterDim + c] = v; }

void symmetrise(FilterCov& p) noexcept {
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        for (std::size_t j = i + 1; j < kFilterDim; ++j) {
            const double s = 0.5 * (cov(p, i, j) + cov(p, j, i));
            set_cov(p, i, j, s);
            set_cov(p, j, i, s);
        }
    }
}

void zero_accel(FilterVec& x, FilterCov& p) noexcept {
    x[2] = 0.0;
    set_cov(p, 0, 2, 0.0);
    set_cov(p, 1, 2, 0.0);
    set_cov(p, 2, 0, 0.0);
    set_cov(p, 2, 1, 0.0);
    set_cov(p, 2, 2, 0.0);
}

[[nodiscard]] FilterCov multiply(const FilterCov& a, const FilterCov& b) noexcept {
    FilterCov out{};
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        for (std::size_t j = 0; j < kFilterDim; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < kFilterDim; ++k) {
                s += a[i * kFilterDim + k] * b[k * kFilterDim + j];
            }
            out[i * kFilterDim + j] = s;
        }
    }
    return out;
}

[[nodiscard]] FilterCov transpose(const FilterCov& a) noexcept {
    FilterCov out{};
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        for (std::size_t j = 0; j < kFilterDim; ++j) {
            out[i * kFilterDim + j] = a[j * kFilterDim + i];
        }
    }
    return out;
}

void add_inplace(FilterCov& a, const FilterCov& b) noexcept {
    for (std::size_t i = 0; i < a.size(); ++i) {
        a[i] += b[i];
    }
}

[[nodiscard]] bool invert_innovation(double s00, double s01, double s11, double& i00, double& i01,
                                     double& i11) noexcept {
    const double det = s00 * s11 - s01 * s01;
    if (!(det > 0.0) || !std::isfinite(det)) {
        return false;
    }
    i00 = s11 / det;
    i11 = s00 / det;
    i01 = -s01 / det;
    return true;
}

struct Innovation {
    double y0 = 0.0;
    double y1 = 0.0;
    double s00 = 0.0;
    double s01 = 0.0;
    double s11 = 0.0;
    double nis = 0.0;
    double i00 = 0.0;
    double i01 = 0.0;
    double i11 = 0.0;
    bool ok = false;
};

[[nodiscard]] Innovation innovation_of(const FilterVec& x, const FilterCov& p, double range_m, double velocity_mps,
                                       const FilterNoise& noise) noexcept {
    Innovation inn;
    inn.y0 = range_m - x[0];
    inn.y1 = velocity_mps - x[1];
    inn.s00 = cov(p, 0, 0) + noise.range_var;
    inn.s01 = cov(p, 0, 1);
    inn.s11 = cov(p, 1, 1) + noise.velocity_var;
    inn.ok = invert_innovation(inn.s00, inn.s01, inn.s11, inn.i00, inn.i01, inn.i11);
    if (inn.ok) {
        inn.nis = inn.y0 * (inn.i00 * inn.y0 + inn.i01 * inn.y1) + inn.y1 * (inn.i01 * inn.y0 + inn.i11 * inn.y1);
    }
    return inn;
}

void joseph_update(FilterVec& x, FilterCov& p, const Innovation& inn, const FilterNoise& noise) noexcept {
    // K = P H^T S^{-1}; H picks the first two states.
    std::array<double, 6> k{};
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        const double p_i0 = cov(p, i, 0);
        const double p_i1 = cov(p, i, 1);
        k[i * 2] = p_i0 * inn.i00 + p_i1 * inn.i01;
        k[i * 2 + 1] = p_i0 * inn.i01 + p_i1 * inn.i11;
    }
    x[0] += k[0] * inn.y0 + k[1] * inn.y1;
    x[1] += k[2] * inn.y0 + k[3] * inn.y1;
    x[2] += k[4] * inn.y0 + k[5] * inn.y1;

    FilterCov a{};
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        for (std::size_t j = 0; j < kFilterDim; ++j) {
            const double kh = (j == 0 ? k[i * 2] : 0.0) + (j == 1 ? k[i * 2 + 1] : 0.0);
            set_cov(a, i, j, (i == j ? 1.0 : 0.0) - kh);
        }
    }
    FilterCov joseph = multiply(multiply(a, p), transpose(a));
    FilterCov krk{};
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        for (std::size_t j = 0; j < kFilterDim; ++j) {
            set_cov(krk, i, j,
                    k[i * 2] * noise.range_var * k[j * 2] + k[i * 2 + 1] * noise.velocity_var * k[j * 2 + 1]);
        }
    }
    add_inplace(joseph, krk);
    p = joseph;
    symmetrise(p);
}

void predict_linear(FilterVec& x, FilterCov& p, const FilterCov& f, const FilterCov& q) noexcept {
    FilterVec xp{};
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        xp[i] = f[i * kFilterDim] * x[0] + f[i * kFilterDim + 1] * x[1] + f[i * kFilterDim + 2] * x[2];
    }
    x = xp;
    p = multiply(multiply(f, p), transpose(f));
    add_inplace(p, q);
    symmetrise(p);
}

[[nodiscard]] FilterCov cv_transition(double dt) noexcept {
    FilterCov f{};
    set_cov(f, 0, 0, 1.0);
    set_cov(f, 0, 1, -dt);
    set_cov(f, 1, 1, 1.0);
    return f;
}

[[nodiscard]] FilterCov ca_transition(double dt) noexcept {
    FilterCov f{};
    set_cov(f, 0, 0, 1.0);
    set_cov(f, 0, 1, -dt);
    set_cov(f, 0, 2, -0.5 * dt * dt);
    set_cov(f, 1, 1, 1.0);
    set_cov(f, 1, 2, dt);
    set_cov(f, 2, 2, 1.0);
    return f;
}

[[nodiscard]] FilterCov cv_process_noise(double dt, double sigma) noexcept {
    const double q = sigma * sigma;
    const double dt2 = dt * dt;
    const double dt3 = dt2 * dt;
    const double dt4 = dt2 * dt2;
    FilterCov out{};
    set_cov(out, 0, 0, q * dt4 / 4.0);
    set_cov(out, 0, 1, -q * dt3 / 2.0);
    set_cov(out, 1, 0, -q * dt3 / 2.0);
    set_cov(out, 1, 1, q * dt2);
    return out;
}

[[nodiscard]] FilterCov ca_process_noise(double dt, double sigma) noexcept {
    // Discrete white-noise acceleration: closing accel changes by N(0, sigma^2).
    const double g0 = -0.5 * dt * dt;
    const double g1 = dt;
    const double g2 = 1.0;
    const double q = sigma * sigma;
    FilterCov out{};
    const std::array<double, 3> g{{g0, g1, g2}};
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        for (std::size_t j = 0; j < kFilterDim; ++j) {
            set_cov(out, i, j, q * g[i] * g[j]);
        }
    }
    return out;
}

void init_state(FilterVec& x, FilterCov& p, double range_m, double velocity_mps, const FilterNoise& noise,
                bool accel_state) noexcept {
    x = {{range_m, velocity_mps, 0.0}};
    p = {};
    set_cov(p, 0, 0, noise.range_var);
    set_cov(p, 1, 1, noise.velocity_var);
    if (accel_state) {
        set_cov(p, 2, 2, noise.process_sigma * noise.process_sigma);
    }
}

[[nodiscard]] double log_likelihood(const Innovation& inn) noexcept {
    if (!inn.ok) {
        return -1.0e6;
    }
    const double det = inn.s00 * inn.s11 - inn.s01 * inn.s01;
    if (!(det > 0.0)) {
        return -1.0e6;
    }
    return -0.5 * (2.0 * std::log(2.0 * kPi) + std::log(det) + inn.nis);
}

void combine_imm(ImmFilter& filter) noexcept {
    const double m0 = filter.mu[0];
    const double m1 = filter.mu[1];
    for (std::size_t i = 0; i < kFilterDim; ++i) {
        filter.x[i] = m0 * filter.quiet.x[i] + m1 * filter.manoeuvre.x[i];
    }
    filter.p = {};
    for (std::size_t model = 0; model < 2; ++model) {
        const FilterVec& xm = model == 0 ? filter.quiet.x : filter.manoeuvre.x;
        const FilterCov& pm = model == 0 ? filter.quiet.p : filter.manoeuvre.p;
        const double w = filter.mu[model];
        FilterVec d{};
        for (std::size_t i = 0; i < kFilterDim; ++i) {
            d[i] = xm[i] - filter.x[i];
        }
        for (std::size_t i = 0; i < kFilterDim; ++i) {
            for (std::size_t j = 0; j < kFilterDim; ++j) {
                filter.p[i * kFilterDim + j] += w * (pm[i * kFilterDim + j] + d[i] * d[j]);
            }
        }
    }
    symmetrise(filter.p);
}

void mix_imm(ImmFilter& filter, double switch_prob) noexcept {
    const double stay = 1.0 - switch_prob;
    const std::array<double, 4> pi{{stay, switch_prob, switch_prob, stay}};
    std::array<double, 2> c{};
    c[0] = pi[0] * filter.mu[0] + pi[2] * filter.mu[1];
    c[1] = pi[1] * filter.mu[0] + pi[3] * filter.mu[1];
    c[0] = std::max(c[0], kMinProb);
    c[1] = std::max(c[1], kMinProb);

    const std::array<FilterVec, 2> xs{{filter.quiet.x, filter.manoeuvre.x}};
    const std::array<FilterCov, 2> ps{{filter.quiet.p, filter.manoeuvre.p}};
    std::array<FilterVec, 2> mixed_x{};
    std::array<FilterCov, 2> mixed_p{};
    for (std::size_t j = 0; j < 2; ++j) {
        std::array<double, 2> w{{pi[j] * filter.mu[0] / c[j], pi[2 + j] * filter.mu[1] / c[j]}};
        const double wsum = w[0] + w[1];
        w[0] /= wsum;
        w[1] /= wsum;
        for (std::size_t i = 0; i < kFilterDim; ++i) {
            mixed_x[j][i] = w[0] * xs[0][i] + w[1] * xs[1][i];
        }
        mixed_p[j] = {};
        for (std::size_t m = 0; m < 2; ++m) {
            FilterVec d{};
            for (std::size_t i = 0; i < kFilterDim; ++i) {
                d[i] = xs[m][i] - mixed_x[j][i];
            }
            for (std::size_t i = 0; i < kFilterDim; ++i) {
                for (std::size_t k = 0; k < kFilterDim; ++k) {
                    mixed_p[j][i * kFilterDim + k] += w[m] * (ps[m][i * kFilterDim + k] + d[i] * d[k]);
                }
            }
        }
        symmetrise(mixed_p[j]);
    }
    filter.quiet.x = mixed_x[0];
    filter.quiet.p = mixed_p[0];
    filter.manoeuvre.x = mixed_x[1];
    filter.manoeuvre.p = mixed_p[1];
    filter.mu = c;
    const double sum = filter.mu[0] + filter.mu[1];
    filter.mu[0] /= sum;
    filter.mu[1] /= sum;
}

void normalise_log_mu(ImmFilter& filter, double log0, double log1) noexcept {
    const double peak = std::max(log0, log1);
    const double e0 = std::exp(log0 - peak);
    const double e1 = std::exp(log1 - peak);
    const double sum = e0 + e1;
    filter.mu[0] = std::max(e0 / sum, kMinProb);
    filter.mu[1] = std::max(e1 / sum, kMinProb);
    const double s = filter.mu[0] + filter.mu[1];
    filter.mu[0] /= s;
    filter.mu[1] /= s;
}

}  // namespace

void init_cv(CvFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise) {
    init_state(filter.x, filter.p, range_m, velocity_mps, noise, false);
}

void predict_cv(CvFilter& filter, double dt, double process_sigma) {
    predict_linear(filter.x, filter.p, cv_transition(dt), cv_process_noise(dt, process_sigma));
    zero_accel(filter.x, filter.p);
}

double update_cv(CvFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise) {
    const Innovation inn = innovation_of(filter.x, filter.p, range_m, velocity_mps, noise);
    if (inn.ok) {
        joseph_update(filter.x, filter.p, inn, noise);
        zero_accel(filter.x, filter.p);
    }
    return inn.ok ? inn.nis : 0.0;
}

double nis_cv(const CvFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise) {
    const Innovation inn = innovation_of(filter.x, filter.p, range_m, velocity_mps, noise);
    return inn.ok ? inn.nis : 1.0e9;
}

void init_ca(CaFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise) {
    init_state(filter.x, filter.p, range_m, velocity_mps, noise, true);
}

void predict_ca(CaFilter& filter, double dt, double process_sigma) {
    predict_linear(filter.x, filter.p, ca_transition(dt), ca_process_noise(dt, process_sigma));
}

double update_ca(CaFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise) {
    const Innovation inn = innovation_of(filter.x, filter.p, range_m, velocity_mps, noise);
    if (inn.ok) {
        joseph_update(filter.x, filter.p, inn, noise);
    }
    return inn.ok ? inn.nis : 0.0;
}

double nis_ca(const CaFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise) {
    const Innovation inn = innovation_of(filter.x, filter.p, range_m, velocity_mps, noise);
    return inn.ok ? inn.nis : 1.0e9;
}

void init_imm(ImmFilter& filter, double range_m, double velocity_mps, const FilterNoise& quiet,
              const FilterNoise& manoeuvre) {
    init_cv(filter.quiet, range_m, velocity_mps, quiet);
    init_ca(filter.manoeuvre, range_m, velocity_mps, manoeuvre);
    filter.mu = {{0.5, 0.5}};
    combine_imm(filter);
}

void predict_imm(ImmFilter& filter, double dt, double quiet_sigma, double manoeuvre_sigma, double switch_prob) {
    mix_imm(filter, switch_prob);
    predict_cv(filter.quiet, dt, quiet_sigma);
    predict_ca(filter.manoeuvre, dt, manoeuvre_sigma);
    combine_imm(filter);
}

double update_imm(ImmFilter& filter, double range_m, double velocity_mps, const FilterNoise& quiet,
                  const FilterNoise& manoeuvre) {
    const double combined_nis = nis_imm(filter, range_m, velocity_mps, quiet);
    const Innovation inn0 = innovation_of(filter.quiet.x, filter.quiet.p, range_m, velocity_mps, quiet);
    const Innovation inn1 = innovation_of(filter.manoeuvre.x, filter.manoeuvre.p, range_m, velocity_mps, manoeuvre);
    if (inn0.ok) {
        joseph_update(filter.quiet.x, filter.quiet.p, inn0, quiet);
        zero_accel(filter.quiet.x, filter.quiet.p);
    }
    if (inn1.ok) {
        joseph_update(filter.manoeuvre.x, filter.manoeuvre.p, inn1, manoeuvre);
    }
    const double log0 = std::log(std::max(filter.mu[0], kMinProb)) + log_likelihood(inn0);
    const double log1 = std::log(std::max(filter.mu[1], kMinProb)) + log_likelihood(inn1);
    normalise_log_mu(filter, log0, log1);
    combine_imm(filter);
    return combined_nis;
}

double nis_imm(const ImmFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise) {
    CvFilter combined;
    combined.x = filter.x;
    combined.p = filter.p;
    return nis_cv(combined, range_m, velocity_mps, noise);
}

void coast_imm(ImmFilter& filter) { combine_imm(filter); }

bool covariance_spd(const FilterCov& p) noexcept {
    const double p00 = cov(p, 0, 0);
    const double p01 = cov(p, 0, 1);
    const double p10 = cov(p, 1, 0);
    const double p11 = cov(p, 1, 1);
    if (std::abs(p01 - p10) > 1e-9 * (1.0 + std::abs(p01) + std::abs(p10))) {
        return false;
    }
    if (!(p00 > 0.0) || !(p11 > 0.0)) {
        return false;
    }
    return p00 * p11 - p01 * p01 > 0.0;
}

}  // namespace radar
