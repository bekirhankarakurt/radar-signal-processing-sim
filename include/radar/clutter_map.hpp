#pragma once

#include "radar/cfar.hpp"
#include "radar/types.hpp"

namespace radar {

/// Analytic false-alarm probability of a clutter-map CFAR for square-law exponential noise.
/// The background is the mean of `warmup` CPIs followed by `updates` exponential updates with
/// weight `gain`, so CPI i carries a weight a_i (summing to 1) and
/// Pfa = prod_i 1 / (1 + alpha a_i)   (Nitzberg, 1986, is the limit of many updates).
[[nodiscard]] double clutter_map_pfa(double gain, std::size_t warmup, std::size_t updates, double alpha) noexcept;

/// Clutter-map scale factor solving clutter_map_pfa(gain, warmup, updates, alpha) = pfa.
/// With no updates this is ca_cfar_alpha(warmup, pfa).
[[nodiscard]] double clutter_map_alpha(double gain, std::size_t warmup, std::size_t updates, double pfa);

/// Temporal CFAR: every range-Doppler cell is compared with its own history instead of its
/// neighbours. The first `warmup` maps are only averaged and test no cell. Each later map is
/// tested against the background of the maps before it and then folded in:
/// Z <- (1 - gain) Z + gain x. The update is not censored, so a target that stays in one cell
/// raises its own threshold.
class ClutterMapCfar {
public:
    ClutterMapCfar(double gain, std::size_t warmup, double pfa);

    /// Tests one CPI and updates the background. Call once per CPI, in time order.
    /// All maps must have the size of the first one.
    [[nodiscard]] CfarResult detect(const RealMatrix& power_map);

    [[nodiscard]] bool warming_up() const noexcept { return maps_seen_ < warmup_; }
    /// Scale factor for the next map (0 during the warm-up).
    [[nodiscard]] double alpha() const;
    [[nodiscard]] const RealMatrix& background() const noexcept { return background_; }

private:
    double gain_;
    std::size_t warmup_;
    double pfa_;
    std::size_t maps_seen_ = 0;
    RealMatrix background_;
};

}  // namespace radar
