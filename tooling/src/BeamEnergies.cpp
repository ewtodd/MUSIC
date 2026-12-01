#include "BeamEnergies.hpp"
#include "Constants.hpp"
#include "Paths.hpp"
#include "RemixSim.hpp"
#include <TFile.h>
#include <TLeaf.h>
#include <TObjString.h>
#include <TTree.h>
#include <sstream>
#include <string>

namespace BeamEnergies {

TString SimPath() {
  return Paths::DatasetDir() + "/sim_root_files/" +
         Constants::cfg.CROSS_SECTION_CONFIG.BEAM_SIM_FILE;
}

Bool_t Profile(const TString &path, Double_t *dE, Double_t &e_strip0) {
  TFile f(path, "READ");
  if (f.IsZombie())
    return kFALSE;
  TTree *t = static_cast<TTree *>(f.Get("events_MeV"));
  TTree *mc = static_cast<TTree *>(f.Get("MC"));
  if (!t || !mc)
    return kFALSE;
  RemixSim::Event e;
  if (!e.Attach(t))
    return kFALSE;
  for (Int_t s = 0; s < 18; s++)
    dE[s] = 0.0;
  const Long64_t n = t->GetEntries();
  if (n == 0)
    return kFALSE;
  for (Long64_t i = 0; i < n; i++) {
    t->GetEntry(i);
    for (Int_t s = 0; s < 18; s++)
      dE[s] += e.Total(s);
  }
  for (Int_t s = 0; s < 18; s++)
    dE[s] /= Double_t(n);

  TLeaf *gas = mc->GetLeaf("beam_energy_gas");
  TLeaf *dead = mc->GetLeaf("DeadUS_dE");
  if (!gas || !dead)
    return kFALSE;
  const Long64_t nm = mc->GetEntries();
  if (nm == 0)
    return kFALSE;
  Double_t sum = 0.0;
  for (Long64_t i = 0; i < nm; i++) {
    mc->GetEntry(i);
    sum += gas->GetValue() - dead->GetValue();
  }
  e_strip0 = sum / Double_t(nm);
  return kTRUE;
}

Double_t LabAtStrip(const Double_t *dE, Double_t e_strip0, Int_t reac) {
  Double_t e = e_strip0;
  for (Int_t s = 0; s < reac; s++)
    e -= dE[s];
  return e;
}

TString StoppingModel(const TString &path) {
  TFile f(path, "READ");
  if (f.IsZombie())
    return "";
  TObjString *resolved =
      dynamic_cast<TObjString *>(f.Get("metadata/resolved_configuration"));
  if (!resolved)
    return "";
  std::istringstream lines(resolved->GetString().Data());
  std::string line;
  while (std::getline(lines, line)) {
    TString text(line.c_str());
    text = text.Strip(TString::kLeading);
    if (!text.BeginsWith("stopping_model"))
      continue;
    const Ssiz_t open = text.Index("\"");
    const Ssiz_t close = text.Last('"');
    if (open == kNPOS || close <= open)
      return "";
    return TString(text(open + 1, close - open - 1));
  }
  return "";
}

Double_t CmFraction() {
  const CrossSectionConfig &X = Constants::cfg.CROSS_SECTION_CONFIG;
  const Int_t target_a = TargetGasA(X.TARGET_GAS);
  return Double_t(target_a) / Double_t(X.BEAM_A + target_a);
}

} // namespace BeamEnergies
