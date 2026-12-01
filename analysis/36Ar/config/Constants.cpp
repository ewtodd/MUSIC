#include "Constants.hpp"
#include <RtypesCore.h>

namespace Constants {

static DatasetConfig gInstance;

const DatasetConfig &cfg = gInstance;

// 36Ar(a,p)39K, proposed (analysis/36Ar/MUSIC_36Ar(a,p)_proposal.pdf): a 120
// MeV (3.33 MeV/u) 36Ar beam into 90% 4He + 10% CO2. Nothing is measured
// yet, so there are no runs; the cross-section chain draws TALYS alone.
void InitDatasetConfig() {
  gInstance.USE_SOLARIS_DATA = kFALSE;
  gInstance.RUN_NUMBERS = {};

  // The fill pressure is not chosen yet. sim_control simulates 200 to 400
  // Torr with catima and with SRIM, each tagged <pressure>Torr_<model>; the
  // strip energies here come from one of them.
  gInstance.SIM_BEAM_FILE = "traces_36Ar_beam_300Torr_srim.root";

  gInstance.CROSS_SECTION_CONFIG.TARGET_GAS = kHELIUM_CO2_10;
  gInstance.CROSS_SECTION_CONFIG.GAS_PRESSURE_TORR = 300.0;
  gInstance.CROSS_SECTION_CONFIG.GAS_PRESSURE_TORR_ERR = 1.0;
  gInstance.CROSS_SECTION_CONFIG.BEAM_A = 36;
  gInstance.CROSS_SECTION_CONFIG.BEAM_Z = 18;
  gInstance.CROSS_SECTION_CONFIG.BEAM_ELEMENT = "Ar";
  gInstance.CROSS_SECTION_CONFIG.BEAM_SIM_FILE =
      "traces_36Ar_beam_300Torr_srim.root";
  // At 300 Torr the beam stops in the detector; strip 13's centre is the last
  // above the (a,p) threshold (Q = -1.288 MeV), and the Gamow window (E_cm
  // 1.84-3.21 MeV) falls on strips 10-13.
  gInstance.CROSS_SECTION_CONFIG.XS_STRIP_MIN = 2;
  gInstance.CROSS_SECTION_CONFIG.XS_STRIP_MAX = 13;
  gInstance.CROSS_SECTION_CONFIG.PREDICTION_ONLY = kTRUE;
  // Strip 13, the last above the (a,p) threshold, averages 1.6e-8 mb; below
  // that the curves only fall to the threshold.
  gInstance.CROSS_SECTION_CONFIG.PREDICTION_SIGMA_FLOOR_MB = 1.0e-9;
  // Reactions per day at MUSIC's ~25 kHz trigger rate rather than the 6e4 pps
  // beam limit; the proposal asks for three days.
  gInstance.CROSS_SECTION_CONFIG.PREDICTION_BEAM_PPS = 2.5e4;
  gInstance.CROSS_SECTION_CONFIG.PREDICTION_BEAM_HOURS = 24.0;
  gInstance.CROSS_SECTION_CONFIG.PRELIMINARY = kFALSE;

  // (a,p) is the measurement; the rest are what else 40Ca* does at these
  // energies, for the combined figure. (a,a') is the inelastic population of
  // 36Ar, elastic excluded. (a,n) opens at E_cm 8.60 MeV, above strip 2.
  gInstance.CROSS_SECTION_CONFIG.CHANNELS = {
      {"ap", "(#alpha, p)", {"p"}, {}, {}, "", -1},
      {"aa", "(#alpha, #alpha')", {"a"}, {}, {}, "", -1},
      {"ag", "(#alpha, #gamma)", {"g"}, {}, {}, "", -1},
      {"an", "(#alpha, n)", {"n"}, {}, {}, "", -1}};
  // 37Cl's pair: Atomki-V2 covers only Z 26-83.
  gInstance.CROSS_SECTION_CONFIG.TALYS_MODELS = {
      {"TALYS HF + McFadden-Satchler", {"alphaomp 2"}},
      {"TALYS HF + Avrigeanu", {"alphaomp 6"}}};
}

struct InitGuard {
  InitGuard() { InitDatasetConfig(); }
};
static InitGuard gInit;

} // namespace Constants
