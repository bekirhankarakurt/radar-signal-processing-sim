#include "radar/config.hpp"
#include "test_framework.hpp"

#include <filesystem>

using namespace radar;

namespace {

const char* const kScenario = R"(
# comment line
[simulation]
name = unit ; trailing comment
cpis = 3
seed = 99

[radar]
carrier_hz = 10e9
bandwidth_hz = 2e6
pulse_width_s = 20e-6
prf_hz = 5e3
pulses = 32
sample_rate_hz = 4e6
max_range_m = 10000

[processing]
range_window = hamming
doppler_window = taylor
doppler_window_taylor_sll_db = -40
mti = three_pulse
cfar = os
os_rank = 0.5

[target]
range_m = 1000
velocity_mps = 10
rcs_m2 = 2

[target]
range_m = 2000
velocity_mps = -5
rcs_m2 = 0.5
swerling = 1
)";

}  // namespace

TEST(parses_all_sections_and_repeated_targets) {
    const Scenario s = scenario_from_ini(kScenario);
    CHECK(s.name == "unit");
    CHECK(s.cpis == 3);
    CHECK(s.seed == 99);
    CHECK_NEAR(s.radar.carrier_hz, 10e9, 0.0);
    CHECK(s.radar.pulses == 32);
    CHECK(s.processing.range_window.type == WindowType::Hamming);
    CHECK(s.processing.doppler_window.type == WindowType::Taylor);
    CHECK_NEAR(s.processing.doppler_window.taylor_sidelobe_db, -40.0, 0.0);
    CHECK(s.processing.mti == MtiType::ThreePulse);
    CHECK(s.processing.cfar == CfarType::OrderedStatistic);
    CHECK(s.targets.size() == 2);
    CHECK(s.targets[1].swerling == Swerling::One);
    CHECK_NEAR(s.targets[1].velocity_mps, -5.0, 0.0);
}

TEST(derived_radar_quantities) {
    const Scenario s = scenario_from_ini(kScenario);
    CHECK(s.radar.waveform == WaveformType::Lfm);
    CHECK_NEAR(s.radar.effective_bandwidth_hz(), s.radar.bandwidth_hz, 0.0);
    CHECK_NEAR(s.radar.wavelength(), 0.0299792458, 1e-12);
    CHECK_NEAR(s.radar.range_resolution_m(), 74.948, 1e-3);
    CHECK_NEAR(s.radar.unambiguous_range_m(), 29979.2458, 1e-3);
    CHECK_NEAR(s.radar.max_unambiguous_velocity_mps(), 37.474, 1e-3);
    CHECK(s.radar.pulse_samples() == 80);
    CHECK(s.radar.range_bins() == 268);
}

TEST(rejects_bad_input_with_context) {
    CHECK_THROWS(scenario_from_ini("[radar]\nbogus = 1\n"));
    CHECK_THROWS(scenario_from_ini("[nonsense]\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nprf_hz = fast\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nprf_hz = 1\nprf_hz = 2\n"));
    CHECK_THROWS(scenario_from_ini("prf_hz = 1\n"));
    CHECK_THROWS(scenario_from_ini("[radar\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nno equals sign\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\npulses = 2.5\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\nmti = four_pulse\n"));
    CHECK_THROWS(scenario_from_ini("[simulation]\nnoise = maybe\n"));
    try {
        static_cast<void>(scenario_from_ini("\n\n[radar]\nbandwith_hz = 1e6\n"));
        CHECK(false);
    } catch (const std::invalid_argument& e) {
        const std::string msg = e.what();
        CHECK(msg.find("line 3") != std::string::npos);
        CHECK(msg.find("bandwith_hz") != std::string::npos);
    }
}

TEST(validation_catches_inconsistent_parameters) {
    CHECK_THROWS(scenario_from_ini("[radar]\nsample_rate_hz = 1e6\nbandwidth_hz = 5e6\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nprf_hz = 20e3\nmax_range_m = 9000\n"));
    CHECK_THROWS(scenario_from_ini("[target]\nrange_m = 50000\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\ndoppler_fft = 48\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\ncfar_pfa = 1.5\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\nconfirm_hits = 5\nconfirm_window = 4\n"));
}

TEST(tracker_filter_and_target_acceleration) {
    const Scenario s = scenario_from_ini(
        "[tracker]\nfilter = IMM\nprocess_accel_mps2 = 0.5\nprocess_accel_manoeuvre_mps2 = 9\n"
        "range_sigma_m = 0\nvelocity_sigma_mps = 0\ngate_sigma = 4\nimm_switch = 0.1\n"
        "[target]\nrange_m = 2000\nvelocity_mps = 10\naccel_mps2 = 3\n");
    CHECK(s.tracker.filter == TrackerFilter::Imm);
    CHECK_NEAR(s.tracker.process_accel_mps2, 0.5, 0.0);
    CHECK_NEAR(s.tracker.process_accel_manoeuvre_mps2, 9.0, 0.0);
    CHECK_NEAR(s.tracker.gate_sigma, 4.0, 0.0);
    CHECK_NEAR(s.tracker.imm_switch, 0.1, 0.0);
    CHECK_NEAR(s.targets[0].accel_mps2, 3.0, 0.0);
    CHECK_NEAR(target_range_at(s.targets[0], 2.0), 2000.0 - 10.0 * 2.0 - 0.5 * 3.0 * 4.0, 1e-12);
    CHECK_NEAR(target_velocity_at(s.targets[0], 2.0), 16.0, 1e-12);
    CHECK(scenario_from_ini("[tracker]\nfilter = kalman\n").tracker.filter == TrackerFilter::Kalman);
    CHECK(Scenario{}.tracker.filter == TrackerFilter::AlphaBeta);
    CHECK(to_string(TrackerFilter::AlphaBeta) == "alpha_beta");
    CHECK_THROWS(scenario_from_ini("[tracker]\nfilter = particle\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\nprocess_accel_mps2 = 0\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\nprocess_accel_manoeuvre_mps2 = -1\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\nrange_sigma_m = -0.1\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\nvelocity_sigma_mps = -1\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\ngate_sigma = 0\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\nimm_switch = 0\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\nimm_switch = 1\n"));
    CHECK_THROWS(scenario_from_ini("[tracker]\ngate_sigma = nan\n"));
}

TEST(shipped_scenarios_load) {
    const std::filesystem::path dir = std::filesystem::path(RADAR_SOURCE_DIR) / "scenarios";
    std::size_t count = 0;
    for (const auto& entry : std::filesystem::directory_iterator(dir)) {
        if (entry.path().extension() == ".ini") {
            const Scenario s = load_scenario(entry.path());
            CHECK(s.radar.pulses >= 4);
            ++count;
        }
    }
    CHECK(count >= 1);
    CHECK_THROWS(load_scenario(dir / "does_not_exist.ini"));
}

TEST(enum_names) {
    CHECK(to_string(WaveformType::Lfm) == "lfm");
    CHECK(to_string(WaveformType::Barker) == "barker");
    CHECK(to_string(WaveformType::P4) == "p4");
    CHECK(to_string(MtiType::TwoPulse) == "two_pulse");
    CHECK(to_string(CfarType::OrderedStatistic) == "OS-CFAR");
    CHECK(to_string(CfarType::GreatestOf) == "GO-CFAR");
    CHECK(to_string(CfarType::SmallestOf) == "SO-CFAR");
    CHECK(to_string(Swerling::One) == "Swerling 1");
}

TEST(parses_go_and_so_cfar) {
    CHECK(scenario_from_ini("[processing]\ncfar = go\n").processing.cfar == CfarType::GreatestOf);
    CHECK(scenario_from_ini("[processing]\ncfar = so\n").processing.cfar == CfarType::SmallestOf);
    CHECK(scenario_from_ini("[processing]\ncfar = GO\n").processing.cfar == CfarType::GreatestOf);
}

TEST(clutter_map_configuration) {
    const Scenario s = scenario_from_ini(
        "[simulation]\ncpis = 13\n[processing]\ncfar = CMAP\nclutter_map_gain = 0.2\nclutter_map_warmup = 12\n");
    CHECK(s.processing.cfar == CfarType::ClutterMap);
    CHECK_NEAR(s.processing.clutter_map_gain, 0.2, 0.0);
    CHECK(s.processing.clutter_map_warmup == 12);
    CHECK(to_string(CfarType::ClutterMap) == "Clutter-map CFAR");
    // The warm-up must end before the run does, but only when the clutter map is used.
    CHECK_THROWS(scenario_from_ini("[processing]\ncfar = cmap\n"));
    CHECK_THROWS(scenario_from_ini("[simulation]\ncpis = 12\n[processing]\ncfar = cmap\nclutter_map_warmup = 12\n"));
    CHECK(scenario_from_ini("[processing]\nclutter_map_warmup = 12\n").cpis == 1);
    CHECK_THROWS(scenario_from_ini("[processing]\nclutter_map_warmup = 0\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\nclutter_map_warmup = 2.5\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\nclutter_map_warmup = -1\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\nclutter_map_gain = 0\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\nclutter_map_gain = 1.01\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\nclutter_map_gain = nan\n"));
    CHECK_THROWS(scenario_from_ini("[processing]\nclutter_map_gain = fast\n"));
}

TEST(barker_waveform_configuration) {
    const Scenario s = scenario_from_ini(R"(
[radar]
waveform = Barker
barker_length = 7
pulse_width_s = 14e-6
sample_rate_hz = 1e6
bandwidth_hz = 8e6
max_range_m = 5000
prf_hz = 5e3
)");
    CHECK(s.radar.waveform == WaveformType::Barker);
    CHECK(s.radar.barker_length == 7);
    CHECK(s.radar.sample_rate_hz < s.radar.bandwidth_hz);  // the LFM sampling rule does not apply
    const double chip = s.radar.pulse_width_s / static_cast<double>(s.radar.barker_length);
    CHECK_NEAR(s.radar.effective_bandwidth_hz(), 1.0 / chip, 1e-6);
    CHECK_NEAR(s.radar.range_resolution_m(), kSpeedOfLight * chip / 2.0, 1e-6);
    CHECK(scenario_from_ini("[radar]\nwaveform = LFM\n").radar.waveform == WaveformType::Lfm);
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = p3\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = barker\nbarker_length = 6\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = barker\nbarker_length = 12\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = barker\nbarker_length = 1\n"));
    // 10 samples across 13 chips: each chip is shorter than one sample.
    CHECK_THROWS(scenario_from_ini(
        "[radar]\nwaveform = barker\nbarker_length = 13\npulse_width_s = 10e-6\nsample_rate_hz = 1e6\n"));
}

TEST(p4_waveform_configuration) {
    const Scenario s = scenario_from_ini(R"(
[radar]
waveform = P4
p4_length = 64
pulse_width_s = 12.8e-6
sample_rate_hz = 5e6
bandwidth_hz = 8e6
max_range_m = 5000
prf_hz = 5e3
)");
    CHECK(s.radar.waveform == WaveformType::P4);
    CHECK(s.radar.code_length() == 64);
    const double chip = s.radar.pulse_width_s / 64.0;
    CHECK_NEAR(s.radar.effective_bandwidth_hz(), 1.0 / chip, 1e-6);
    CHECK_NEAR(s.radar.range_resolution_m(), kSpeedOfLight * chip / 2.0, 1e-6);
    CHECK(Scenario{}.radar.code_length() == 0);
    // The defaults (10 us at 10 MHz) hold exactly 100 one-sample chips.
    CHECK(scenario_from_ini("[radar]\nwaveform = p4\n").radar.code_length() == 100);
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = p4\np4_length = 101\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = p4\np4_length = 0\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = p4\np4_length = 1\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = p4\np4_length = -4\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = p4\np4_length = 8.5\n"));
    CHECK_THROWS(scenario_from_ini("[radar]\nwaveform = p4\np4_length = many\n"));
}

TEST_MAIN()
