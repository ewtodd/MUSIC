/// talys-xs: Hauser-Feshbach cross sections from TALYS for this dataset's
/// reaction, written as ROOT graphs cross-section overlays.
///
/// Runs TALYS in normal kinematics (alpha on the beam nucleus as target; the
/// cross section is the same either way) over a grid of centre-of-mass
/// energies spanning the strips the cross section reports and the reference
/// table, once per configured model, and writes every residual-production
/// channel TALYS produced as a TGraph of E_cm [MeV] vs sigma [mb], named by
/// TALYS's own file stem (rp039090 for Z=39, A=90), into one directory per
/// model (m0, m1, ...) of root_files/talys/talys_xs.root, with the model's
/// label and exact input as TNameds. Every input carries the dataset's
/// shared settings (CrossSectionConfig::TALYS_COMMON_KEYWORDS: level
/// density, accuracy, width fluctuations, binning) before the model's own
/// keywords. With a CrossSectionConfig::TALYS_SUBTRACTION_GRID, every model
/// is run again with each combination of the grid's choices, into g0, g1,
/// ...; only the subtracted share reads those. Which channels make up (a,xn)
/// is the analysis's business, so cross-section sums them itself. Like
/// srim-cache in the simulator, this is the one place the external code is
/// driven; everything downstream only reads the file.
///
/// TALYS comes from the talys-nix flake input, whose path the build compiles
/// in; TALYS_BIN in the environment overrides it.
#include "BeamEnergies.hpp"
#include "Constants.hpp"
#include "InitUtils.hpp"
#include "Paths.hpp"
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TMath.h>
#include <TNamed.h>
#include <TString.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifndef MUSIC_TALYS_BIN
#define MUSIC_TALYS_BIN ""
#endif
#ifndef MUSIC_TALYS_ATOMKI_V2_DIR
#define MUSIC_TALYS_ATOMKI_V2_DIR ""
#endif

namespace {

// Grid step and the margin past the reported strips' energies. TALYS is
// cheap at these energies, so the grid errs on the fine side: fine enough
// that an exit's threshold lies within one step of its first positive point.
const Double_t kEcmStep = 0.05;
const Double_t kEcmMargin = 1.0;

// One TALYS residual-production file: E [MeV] and xs [mb] rows after the
// YANDF header, with the lab energy converted back to centre-of-mass.
TGraph *ReadResidual(const TString &path, Double_t cm_per_lab) {
  std::ifstream in(path.Data());
  if (!in)
    return nullptr;
  std::vector<Double_t> e, xs;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    Double_t el = 0.0, s = 0.0;
    if (!(ss >> el >> s))
      continue;
    e.push_back(el * cm_per_lab);
    xs.push_back(s);
  }
  if (e.empty())
    return nullptr;
  return new TGraph(Int_t(e.size()), &e[0], &xs[0]);
}

Bool_t WantsAtomkiV2(const TalysModel &model) {
  for (Int_t k = 0; k < Int_t(model.keywords.size()); k++) {
    std::istringstream ss(model.keywords[k].Data());
    std::string key;
    Int_t value = 0;
    if ((ss >> key >> value) && key == "alphaomp" && value == 9)
      return kTRUE;
  }
  return kFALSE;
}

void ClearWorkDir(const TString &work) {
  TSystemDirectory sd("work", work);
  TList *files = sd.GetListOfFiles();
  if (!files)
    return;
  for (TIter it(files); TObject *o = it();) {
    const TString name = o->GetName();
    if (name.EndsWith(".tot") || name == "talys.out" ||
        name == "alphaomp9real.gnu")
      gSystem->Unlink(work + "/" + name);
  }
  delete files;
}

Bool_t TalysSucceeded(const TString &out_path) {
  std::ifstream in(out_path.Data());
  std::string line;
  while (std::getline(in, line))
    if (line.find("congratulates you with this successful calculation") !=
        std::string::npos)
      return kTRUE;
  return kFALSE;
}

TString TalysErrorLine(const TString &out_path) {
  std::ifstream in(out_path.Data());
  std::string line;
  while (std::getline(in, line))
    if (line.find("TALYS-error") != std::string::npos)
      return TString(line.c_str()).Strip(TString::kBoth);
  return "no TALYS-error line found";
}

// Run one model in its own work directory and write its graphs into `dir`.
// Returns the number of residual channels written, -1 on a TALYS failure.
Int_t RunModel(const TalysModel &model, const TString &work,
               const TString &talys, const TString &energies,
               Double_t cm_per_lab, TDirectory *dir) {
  const CrossSectionConfig &X = Constants::cfg.CROSS_SECTION_CONFIG;
  gSystem->mkdir(work, kTRUE);
  ClearWorkDir(work);
  if (WantsAtomkiV2(model)) {
    const Char_t *env = gSystem->Getenv("TALYS_ATOMKI_V2_DIR");
    const TString pot_dir = (env && env[0] != '\0')
                                ? TString(env)
                                : TString(MUSIC_TALYS_ATOMKI_V2_DIR);
    if (pot_dir.IsNull()) {
      std::cerr << "talys-xs: " << model.label
                << " needs alphaomp 9 but TALYS_ATOMKI_V2_DIR is not set"
                << std::endl;
      return -1;
    }
    const TString pot = pot_dir + Form("/z%03da%03da_talys_alphaomp9real.gnu",
                                       X.BEAM_Z, X.BEAM_A);
    if (gSystem->AccessPathName(pot, kReadPermission)) {
      std::cerr << "talys-xs: no Atomki-V2 potential for Z=" << X.BEAM_Z
                << " A=" << X.BEAM_A << " at " << pot << std::endl;
      return -1;
    }
    if (gSystem->Symlink(pot, work + "/alphaomp9real.gnu") != 0) {
      std::cerr << "talys-xs: cannot link " << pot << " into " << work
                << std::endl;
      return -1;
    }
  }
  std::ostringstream input_ss;
  input_ss << "# Written by talys-xs for " << Paths::DatasetName() << ": "
           << model.label << std::endl;
  input_ss << "projectile a" << std::endl;
  input_ss << "element " << X.BEAM_ELEMENT << std::endl;
  input_ss << Form("mass %d", X.BEAM_A) << std::endl;
  input_ss << "energy energies" << std::endl;
  // The shared settings first, then the model's own, which win where they
  // repeat one (TALYS keeps the last value read).
  if (!X.TALYS_COMMON_KEYWORDS.empty()) {
    input_ss << "#" << std::endl;
    input_ss << "# common settings (CROSS_SECTION_CONFIG.TALYS_COMMON_KEYWORDS)"
             << std::endl;
  }
  for (Int_t k = 0; k < Int_t(X.TALYS_COMMON_KEYWORDS.size()); k++)
    input_ss << X.TALYS_COMMON_KEYWORDS[k] << std::endl;
  input_ss << "#" << std::endl;
  input_ss << "# model: " << model.label << std::endl;
  for (Int_t k = 0; k < Int_t(model.keywords.size()); k++)
    input_ss << model.keywords[k] << std::endl;
  const TString input = input_ss.str();
  {
    std::ofstream en((work + "/energies").Data());
    en << energies;
    std::ofstream inp((work + "/talys.inp").Data());
    inp << input;
  }
  for (Int_t k = 0; k < Int_t(model.keywords.size()); k++)
    std::cout << "    " << model.keywords[k] << std::endl;
  const TString cmd = Form("cd '%s' && '%s' < talys.inp > talys.out 2>&1",
                           work.Data(), talys.Data());
  if (std::system(cmd.Data()) != 0 || !TalysSucceeded(work + "/talys.out")) {
    std::cerr << "talys-xs: TALYS failed for " << model.label << ": "
              << TalysErrorLine(work + "/talys.out") << "; see " << work
              << "/talys.out" << std::endl;
    return -1;
  }

  dir->cd();
  TNamed("label", model.label.Data()).Write();
  TNamed("input", input.Data()).Write();
  Int_t n_graphs = 0;
  TSystemDirectory sd("work", work);
  TList *files = sd.GetListOfFiles();
  for (TIter it(files); TObject *o = it();) {
    const TString name = o->GetName();
    Int_t z = 0, a = 0;
    if (!name.EndsWith(".tot") || sscanf(name.Data(), "rp%3d%3d", &z, &a) != 2)
      continue;
    TGraph *g = ReadResidual(work + "/" + name, cm_per_lab);
    if (!g)
      continue;
    g->SetName(Form("rp%03d%03d", z, a));
    g->SetTitle(Form("Z=%d A=%d residual production;E_{c.m.} [MeV];#sigma "
                     "[mb]",
                     z, a));
    g->Write();
    delete g;
    n_graphs++;
  }
  delete files;
  return n_graphs;
}

} // namespace

int main() {
  InitUtils::SetROOTPreferences(PlotSaveFormat::kPNGAndPDF,
                                Paths::ResultsDir() + "/plots",
                                Paths::ResultsDir() + "/root_files");
  const CrossSectionConfig &X = Constants::cfg.CROSS_SECTION_CONFIG;
  if (X.BEAM_A <= 0 || X.BEAM_Z <= 0 || X.BEAM_ELEMENT.IsNull() ||
      X.BEAM_SIM_FILE.IsNull() || X.TALYS_MODELS.empty()) {
    std::cerr << "talys-xs: this dataset's CROSS_SECTION_CONFIG needs BEAM_A, "
                 "BEAM_Z, BEAM_ELEMENT, BEAM_SIM_FILE and at least one "
                 "TALYS model"
              << std::endl;
    return 1;
  }
  const Char_t *env = gSystem->Getenv("TALYS_BIN");
  TString talys = (env && env[0] != '\0') ? TString(env) : MUSIC_TALYS_BIN;
  if (talys.IsNull())
    talys = "talys";

  // The grid spans the reported strips at their reported energies plus a
  // margin and the reference table, so the curve is drawn under every point.
  Double_t dE[18];
  Double_t e_strip0 = 0.0;
  if (!BeamEnergies::Profile(BeamEnergies::SimPath(), dE, e_strip0)) {
    std::cerr << "talys-xs: cannot read the simulated beam at "
              << BeamEnergies::SimPath() << std::endl;
    return 1;
  }
  const Double_t cm_frac = BeamEnergies::CmFraction();
  // TALYS runs the reaction the other way round, alpha on the beam nucleus,
  // so its lab energy is E_cm * (A_b + A_t) / A_b.
  const Double_t lab_per_cm =
      Double_t(X.BEAM_A + TargetGasA(X.TARGET_GAS)) / Double_t(X.BEAM_A);
  Double_t e_hi =
      BeamEnergies::LabAtStrip(dE, e_strip0, X.XS_STRIP_MIN) * cm_frac +
      kEcmMargin;
  Double_t e_lo = TMath::Max(
      kEcmStep, (BeamEnergies::LabAtStrip(dE, e_strip0, X.XS_STRIP_MAX) -
                 dE[X.XS_STRIP_MAX]) *
                        cm_frac -
                    kEcmMargin);
  // ...widened to cover every channel's published table.
  for (Int_t c = 0; c < Int_t(X.CHANNELS.size()); c++)
    for (Int_t k = 0; k < Int_t(X.CHANNELS[c].reference_xs.size()); k++) {
      e_lo = TMath::Min(e_lo, X.CHANNELS[c].reference_xs[k][0] - kEcmMargin);
      e_hi = TMath::Max(e_hi, X.CHANNELS[c].reference_xs[k][0] + kEcmMargin);
    }
  const Double_t ecm_lo =
      kEcmStep * std::floor(TMath::Max(kEcmStep, e_lo) / kEcmStep);
  const Double_t ecm_hi = kEcmStep * std::ceil(e_hi / kEcmStep);
  std::ostringstream energies_ss;
  for (Double_t ecm = ecm_lo; ecm <= ecm_hi + 1.0e-9; ecm += kEcmStep)
    energies_ss << Form("%.4f", ecm * lab_per_cm) << std::endl;
  const TString energies = energies_ss.str();

  // Everything TALYS touches lives under root_files/talys, which git
  // ignores: one run per model under work/, the graphs beside them.
  const TString talys_dir = Paths::ResultsDir() + "/root_files/talys";
  const TString out_path = talys_dir + "/talys_xs.root";
  gSystem->mkdir(talys_dir, kTRUE);
  TFile out(out_path, "RECREATE");
  if (out.IsZombie()) {
    std::cerr << "talys-xs: cannot write " << out_path << std::endl;
    return 1;
  }
  TNamed("talys", talys.Data()).Write();
  std::cout << "talys-xs: alpha + " << X.BEAM_A << X.BEAM_ELEMENT << ", E_cm "
            << ecm_lo << ".." << ecm_hi << " MeV (strips " << X.XS_STRIP_MIN
            << ".." << X.XS_STRIP_MAX << "), " << X.TALYS_MODELS.size()
            << " model(s), " << talys << std::endl;
  for (Int_t m = 0; m < Int_t(X.TALYS_MODELS.size()); m++) {
    const TalysModel &model = X.TALYS_MODELS[m];
    std::cout << "  m" << m << ": " << model.label << std::endl;
    TDirectory *dir = out.mkdir(Form("m%d", m));
    const Int_t n = RunModel(model, talys_dir + Form("/work/m%d", m), talys,
                             energies, 1.0 / lab_per_cm, dir);
    if (n <= 0) {
      if (n == 0)
        std::cerr << "talys-xs: no residual-production files for "
                  << model.label << std::endl;
      return 1;
    }
    std::cout << "    " << n << " residual channels" << std::endl;
  }

  // The subtraction grid: every model with one choice from each axis, the
  // axes' keywords after the model's own. Only cross-section's subtracted
  // share reads these.
  const std::vector<std::vector<TalysModel>> &axes = X.TALYS_SUBTRACTION_GRID;
  Int_t n_grid = axes.empty() ? 0 : Int_t(X.TALYS_MODELS.size());
  for (Int_t a = 0; a < Int_t(axes.size()); a++)
    n_grid *= Int_t(axes[a].size());
  if (n_grid > 0)
    std::cout << "talys-xs: subtraction grid, " << n_grid << " runs ("
              << X.TALYS_MODELS.size() << " model(s) x " << axes.size()
              << " axes)" << std::endl;
  for (Int_t g = 0; g < n_grid; g++) {
    // Mixed radix: the model varies slowest, the last axis fastest.
    Int_t rest = g;
    std::vector<Int_t> pick(axes.size(), 0);
    for (Int_t a = Int_t(axes.size()) - 1; a >= 0; a--) {
      pick[a] = rest % Int_t(axes[a].size());
      rest /= Int_t(axes[a].size());
    }
    TalysModel run = X.TALYS_MODELS[rest];
    for (Int_t a = 0; a < Int_t(axes.size()); a++) {
      const TalysModel &choice = axes[a][pick[a]];
      run.label += ", " + choice.label;
      run.keywords.insert(run.keywords.end(), choice.keywords.begin(),
                          choice.keywords.end());
    }
    std::cout << "  g" << g << ": " << run.label << std::endl;
    TDirectory *dir = out.mkdir(Form("g%d", g));
    const Int_t n = RunModel(run, talys_dir + Form("/work/g%d", g), talys,
                             energies, 1.0 / lab_per_cm, dir);
    if (n <= 0) {
      if (n == 0)
        std::cerr << "talys-xs: no residual-production files for " << run.label
                  << std::endl;
      return 1;
    }
  }
  out.Close();
  std::cout << "talys-xs: -> " << out_path << std::endl;
  return 0;
}
