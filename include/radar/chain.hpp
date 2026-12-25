#pragma once

#include "radar/cfar.hpp"
#include "radar/clustering.hpp"
#include "radar/clutter_map.hpp"
#include "radar/config.hpp"
#include "radar/doppler.hpp"
#include "radar/pulse_compression.hpp"
#include "radar/signal_model.hpp"
#include "radar/timing.hpp"
#include "radar/tracker.hpp"

#include <optional>
#include <stdexcept>
#include <vector>

namespace radar {

struct CpiResult {
    RealMatrix rd_map;  ///< Range-Doppler power, noise normalised to 1.
    CfarResult cfar;
    std::vector<Detection> detections;
};

/// The full receive chain for one scenario:
/// pulse compression -> corner turn -> MTI -> Doppler FFT -> CFAR -> clustering.
/// All members are immutable after construction, so one chain can process
/// independent CPIs concurrently. The clutter map is the exception: its state lives in a
/// ClutterMapCfar owned by the caller, who must then process the CPIs in order.
class ProcessingChain {
public:
    explicit ProcessingChain(const Scenario& scenario);

    /// `clutter_map` is required when the scenario selects CfarType::ClutterMap and ignored otherwise.
    [[nodiscard]] CpiResult process(const ComplexMatrix& cube, std::size_t cpi, StageTimer* timer,
                                    ClutterMapCfar* clutter_map = nullptr) const;

    /// Range-Doppler map only (no detection), used by the Monte Carlo engine.
    [[nodiscard]] RealMatrix range_doppler_map(const ComplexMatrix& cube, StageTimer* timer) const;

    [[nodiscard]] const RangeDopplerAxes& axes() const noexcept { return axes_; }
    /// The sliding-window detector. Throws std::logic_error for a clutter-map scenario, which has none.
    [[nodiscard]] const CfarDetector& cfar() const {
        if (!cfar_) {
            throw std::logic_error("clutter-map scenarios have no sliding-window CFAR");
        }
        return *cfar_;
    }
    [[nodiscard]] const PulseCompressor& compressor() const noexcept { return compressor_; }
    [[nodiscard]] const DopplerProcessor& doppler() const noexcept { return doppler_; }

private:
    const Scenario& scenario_;
    PulseCompressor compressor_;
    DopplerProcessor doppler_;
    std::optional<CfarDetector> cfar_;  ///< Empty for a clutter-map scenario.
    RangeDopplerAxes axes_;
};

struct SimulationResult {
    std::vector<CpiResult> cpis;
    std::vector<Detection> detections;  ///< All CPIs, in order.
    std::vector<Track> tracks;          ///< Final track table (all states).
    std::vector<TrackSnapshot> track_history;  ///< Live tracks after every CPI, for quality metrics.
    RangeDopplerAxes axes;
    std::size_t raw_samples = 0;        ///< Complex samples processed across all CPIs.
};

[[nodiscard]] SimulationResult run_simulation(const Scenario& scenario, StageTimer& timer);

}  // namespace radar
