#pragma once

#include <array>
#include <cstddef>

namespace radar {

inline constexpr std::size_t kFilterDim = 3;
using FilterVec = std::array<double, kFilterDim>;
using FilterCov = std::array<double, kFilterDim * kFilterDim>;

/// Measurement and process-noise settings shared by the CV, CA and IMM filters.
struct FilterNoise {
    double range_var = 1.0;
    double velocity_var = 1.0;
    double process_sigma = 1.0;  ///< Quiet CV: white-noise acceleration sigma. CA: driving-noise sigma.
};

/// Constant-velocity filter. State is [range, closing velocity, closing acceleration = 0].
struct CvFilter {
    FilterVec x{};
    FilterCov p{};
};

/// Constant-acceleration filter. State is [range, closing velocity, closing acceleration].
struct CaFilter {
    FilterVec x{};
    FilterCov p{};
};

/// Two-model IMM: quiet CV and a higher-noise manoeuvre model (CA).
struct ImmFilter {
    CvFilter quiet;
    CaFilter manoeuvre;
    std::array<double, 2> mu{{0.5, 0.5}};
    FilterVec x{};
    FilterCov p{};
};

void init_cv(CvFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise);
void predict_cv(CvFilter& filter, double dt, double process_sigma);
/// Joseph-form update. Returns the normalised innovation squared.
double update_cv(CvFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise);
[[nodiscard]] double nis_cv(const CvFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise);

void init_ca(CaFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise);
void predict_ca(CaFilter& filter, double dt, double process_sigma);
double update_ca(CaFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise);
[[nodiscard]] double nis_ca(const CaFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise);

void init_imm(ImmFilter& filter, double range_m, double velocity_mps, const FilterNoise& quiet,
              const FilterNoise& manoeuvre);
void predict_imm(ImmFilter& filter, double dt, double quiet_sigma, double manoeuvre_sigma, double switch_prob);
double update_imm(ImmFilter& filter, double range_m, double velocity_mps, const FilterNoise& quiet,
                  const FilterNoise& manoeuvre);
[[nodiscard]] double nis_imm(const ImmFilter& filter, double range_m, double velocity_mps, const FilterNoise& noise);
void coast_imm(ImmFilter& filter);

/// True when the range-velocity block is symmetric positive definite.
[[nodiscard]] bool covariance_spd(const FilterCov& p) noexcept;

}  // namespace radar
