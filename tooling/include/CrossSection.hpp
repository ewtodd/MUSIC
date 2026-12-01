#ifndef CROSS_SECTION_HPP
#define CROSS_SECTION_HPP
/**
 * @file CrossSection.hpp
 * @brief Absolute cross section per reaction strip, for every declared channel.
 *
 * A read-only pass over the scatter cache and the region cuts, covering every
 * channel in `CrossSectionConfig::CHANNELS`. For each channel and strip:
 *
 *     sigma = N_reac / (N_beam * n_gas * L_strip)
 *
 * where `N_reac` is the number of reactions of that channel at that strip, and
 * `N_beam` the number of beam particles that reached it **under every cut a
 * reaction there also had to pass**.
 *
 * `N_reac` depends on the region mode: the count the mixture fit attributed
 * to the reaction component, uncorrected, with the fit-versus-core
 * disagreement taken as the region systematic; or, in the all-tagged region
 * mode, every tagged event, with the cut-variation counts the fill stored
 * (each beam-selection and identification condition shifted up and down,
 * tagged count and denominator both) folded into the systematic: per
 * condition the larger change of the cross section, added in quadrature
 * with the gas-pressure uncertainty.
 *
 * Beam energies come from the simulated unreacted beam, whose stopping model
 * is chosen to put the beam's Bragg peak in the strip the data shows it in,
 * so each strip's centre-of-mass energy is the simulation's rather than a
 * nominal dE/dx table's — see BeamEnergies. Each
 * channel's TALYS curve is the sum of the residual channels its exit list
 * names, and its shape sets that channel's effective energies.
 */

#include <Rtypes.h>
#include <TMatrixD.h>
#include <TString.h>
#include <map>
#include <utility>
#include <vector>

class TCutG;
class TFile;
class TGraph;
class TH2F;
class TCanvas;
class TPad;
class TObject;
class TGraphErrors;
class TGraphAsymmErrors;
struct CrossSectionChannel;

/**
 * @brief Computes and reports the absolute cross sections.
 *
 * Read-only with respect to the analysis products it consumes: it evaluates the
 * current cache and cuts, and changes none of them.
 */
class CrossSection {
public:
  /**
   * @brief Run every channel and write the tables and figures.
   *
   * Produces the table, the comparison against published values, one figure per
   * channel, and — when more than one channel is configured — the combined
   * figure. With `CrossSectionConfig::PREDICTION_ONLY` there is nothing
   * measured: the figures carry the TALYS curves and the point each strip
   * would give, and the table gives each strip's energies, strip-averaged
   * cross sections, reactions per beam ion, and expected reactions for the
   * configured beam.
   *
   * @return `kFALSE` when a prerequisite is missing, with the reason printed.
   */
  Bool_t Run();

  /**
   * @brief Residual nucleus left by a named exit channel.
   *
   * For an alpha on a beam nucleus, given an exit named as in
   * `CrossSectionChannel::talys_exits`.
   *
   * @param exit   Exit channel name.
   * @param z_beam Beam proton number.
   * @param a_beam Beam mass number.
   * @param[out] z Residue proton number.
   * @param[out] a Residue mass number.
   *
   * @return `kFALSE` when the name does not parse, leaving the outputs unset.
   */
  static Bool_t ExitResidue(const TString &exit, Int_t z_beam, Int_t a_beam,
                            Int_t &z, Int_t &a);
  /// @brief Display label for a channel.
  /// @param ch Channel to label.
  /// @return Its configured label, or one derived from its exit list when it
  ///         has none.
  static TString Label(const CrossSectionChannel &ch);
  /// Label the channel's subtracted exits, or return an empty string.
  static TString SubtractedLabel(const CrossSectionChannel &ch);

private:
  /// A model's summed exits: the positive points only, and the energy range
  /// TALYS was run over. Below the first positive point and inside that range
  /// the cross section is zero (the exit's threshold), not unknown.
  struct TalysCurve {
    TString label;
    TGraph *axn;
    Double_t e_lo = 0.0, e_hi = 0.0; // E_cm [MeV]
  };
  struct Point {
    Int_t reac;
    Double_t e_in, e_out, e_eff, e_eff_lo, e_eff_hi; // E_cm [MeV]
    /// Tagged (in-region) count before the subtraction.
    Double_t n_tag;
    Double_t n_reac, n_denom;
    /// Fraction removed from the tagged count and half its model spread.
    Double_t sub_frac, sub_frac_err;
    Double_t sigma, sys; // [mb]
    /// Statistical error below and above the point [mb]: Feldman-Cousins
    /// on the Poisson count under FELDMAN_COUSINS_MAX_COUNT, root-N above.
    Double_t stat_lo, stat_hi;
    Double_t ErrLo() const; ///< stat_lo and sys in quadrature
    Double_t ErrHi() const; ///< stat_hi and sys in quadrature
  };
  /// A control strip (CrossSectionConfig::CONTROL_STRIP_MAX): its tags, the
  /// beam reaching it, and for every subtraction model the strip-averaged
  /// cross sections of the kept and the subtracted exits [mb].
  struct ControlPoint {
    Int_t reac;
    Double_t e_in, e_out; // E_cm [MeV]
    Double_t n_tag, n_denom;
    std::vector<Double_t> keep_avg, drop_avg;
  };
  struct ChannelResult {
    const CrossSectionChannel *ch;
    std::vector<TalysCurve> talys;
    /// TALYS curves for the exits listed in `subtract_exits`.
    std::vector<TalysCurve> talys_sub;
    /// The channel's and the subtracted exits' curves for every run of the
    /// subtraction grid (CrossSectionConfig::TALYS_SUBTRACTION_GRID); empty
    /// without one, and the subtracted share then comes from talys and
    /// talys_sub.
    std::vector<TalysCurve> grid, grid_sub;
    std::vector<Point> points;
    std::vector<ControlPoint> controls;
  };
  /// Fit components, with kept exits before subtracted exits. Only the kept
  /// exits (the first `n_keep`) are fitted: the points already have the
  /// subtracted exits removed, so those are carried for the figure only.
  struct FitComponents {
    std::vector<TGraph *> graph;
    std::vector<TString> label;
    std::vector<TString> tag;
    Int_t n_keep = 0;
    Int_t Size() const { return Int_t(graph.size()); }
  };
  /// The per-exit scale fit, post-pinning: the scales and their errors
  /// (0 for subtracted exits, which are not fitted), the free and pinned
  /// exit indices, the covariance of the free scales, the chi2, and `nf`,
  /// the number of free scales.
  struct ScaleFit {
    std::vector<Double_t> scale;
    std::vector<Double_t> scale_err;
    std::vector<Int_t> free_idx;
    std::vector<Int_t> pinned;
    TMatrixD cov;
    Double_t chi2 = 0.0;
    Int_t nf = 0;
  };
  /// The fit figure's axis bounds (extended by the published points) and
  /// the largest |pull| + 1.
  struct FitFrame {
    Double_t fx_lo = 1.0e9, fx_hi = -1.0e9, fy_lo = 1.0e9, fy_hi = -1.0e9;
    Double_t pull_max = 0.0;
  };
  /// The fit figure's canvas and pads, the margins its side-legend geometry
  /// is built from, and the legend's line entries in draw order.
  struct FitPanels {
    TCanvas *c = nullptr;
    TPad *plot = nullptr;
    TPad *side = nullptr;
    TPad *top = nullptr;
    TPad *bottom = nullptr;
    Int_t plot_right_margin_px = 0;
    Int_t extra_width_px = 0;
    std::vector<std::pair<TObject *, TString>> entries;
  };

  Bool_t LoadCache();
  Bool_t LoadBeam();
  // The target atoms per cm^3 at the fill conditions and per cm^2 across one
  // strip (n_gas_, areal_).
  void SetGasDensity();

  // CrossSectionConfig::PREDICTION_ONLY: every channel's TALYS curves with the
  // point each strip would give, its strip table, and its figure; reads no
  // scatter cache or region cut.
  Bool_t RunPrediction();
  // The point a strip would give if the first model were right: its
  // strip-averaged cross section at its effective energy, with the strip's
  // extent and the models' spread in that energy as the energy error. kFALSE
  // when the model gives nothing across the strip.
  Bool_t PredictedPoint(const std::vector<TalysCurve> &talys, Int_t reac,
                        Point &pt) const;
  // A prediction's table: per strip its centre-of-mass energies, each model's
  // strip-averaged cross section, the reactions per beam ion, and with a
  // beam configured the expected reactions.
  void PrintPrediction(const ChannelResult &r) const;
  // Widen a prediction figure's frame to the energies the reported strips
  // span and to the curves over them.
  void
  ExtendPredictionFrame(const std::vector<std::pair<TGraph *, TString>> &curves,
                        Double_t &x_lo, Double_t &x_hi, Double_t &y_lo,
                        Double_t &y_hi) const;
  // kFALSE, with the reason printed, when an exit or subtracted exit of the
  // channel does not name light particles.
  Bool_t ExitsParse(const CrossSectionChannel &ch) const;

  // Every residual-production graph of every model in
  // root_files/talys/talys_xs.root, keyed by model then (Z, A); with a
  // subtraction grid configured, its runs too.
  void LoadTalys();

  // Sum the named exits for each TALYS model, or with `grid` for each run of
  // the subtraction grid (one summary line instead of one per run).
  std::vector<TalysCurve> ExitCurves(const CrossSectionChannel &ch,
                                     const std::vector<TString> &exits,
                                     const char *what,
                                     Bool_t grid = kFALSE) const;
  Bool_t RunChannel(const CrossSectionChannel &ch, ChannelResult &out);

  // One strip's point, or kFALSE (with a printed reason) when it has none.
  // `talys` sets the effective energy; the subtracted share is sub_drop's
  // over sub_keep's plus sub_drop's, paired by label.
  Bool_t Strip(const CrossSectionChannel &ch,
               const std::vector<TalysCurve> &talys,
               const std::vector<TalysCurve> &sub_keep,
               const std::vector<TalysCurve> &sub_drop, Int_t reac, Point &pt);

  // The strip's entrance and exit centre-of-mass energies [MeV].
  void StripEnergies(Int_t reac, Double_t &e_in, Double_t &e_out) const;

  // One control strip's counts and model averages, or kFALSE (with a printed
  // reason) when the cache or the cuts do not reach it. Kept and subtracted
  // curves are paired by label.
  Bool_t ControlStrip(const CrossSectionChannel &ch,
                      const std::vector<TalysCurve> &sub_keep,
                      const std::vector<TalysCurve> &sub_drop, Int_t reac,
                      ControlPoint &cp);

  // The control-region report: the rate at which the subtracted exits pass
  // the selection, and on every measured strip the cross section with the
  // subtracted share scaled, with the control-measured subtraction, and a
  // Currie detection test against the control-measured background.
  void ReportControls(const ChannelResult &r,
                      const std::vector<TalysCurve> &sub_drop) const;
  void CompareReference(const ChannelResult &r) const;

  // The figure for these channels; name is the file's basename.
  void Draw(const std::vector<const ChannelResult *> &rs,
            const TString &name) const;
  // The second figure: one model's sum and per-exit curves, the sum with a
  // scale per exit fitted to the points, and a deviation panel.
  void DrawFit(const ChannelResult &r, const TString &name) const;
  // The model's per-exit curves for the fit figure, or kFALSE (with the
  // reason printed) when it has none of the channel's exits.
  Bool_t CollectFitComponents(const ChannelResult &r, Int_t m,
                              FitComponents &comp) const;
  // The weighted least-squares scale per kept exit; negative scales are
  // pinned at zero. Subtracted exits are not fitted.
  void FitExitScales(const ChannelResult &r, const FitComponents &comp,
                     ScaleFit &fs) const;
  // The "scaled to this work's points" block: the per-exit lines, the
  // free-scale correlations, chi2, and the pull table header.
  void PrintScaleFit(const CrossSectionChannel &ch, Int_t m,
                     const FitComponents &comp, const ScaleFit &fs,
                     Int_t np) const;
  // The scaled sum and its 3-sigma band on the model's grid, and the
  // unscaled sum; kFALSE (the caller returns) when the grid is empty.
  Bool_t BuildScaledCurves(const ChannelResult &r, const FitComponents &comp,
                           const ScaleFit &fs, TGraph *&sum, TGraph *&fit,
                           TGraphErrors *&band) const;
  // The measured and deviation graphs and each point's pull (printed as a
  // row); extends the frame.
  void BuildMeasuredGraphs(const ChannelResult &r, TGraph *fit,
                           TGraphAsymmErrors *&measured,
                           TGraphAsymmErrors *&deviation,
                           FitFrame &frame) const;
  // The published reference points, nullptr when the channel has none;
  // extends the frame.
  TGraphAsymmErrors *BuildPublishedGraph(const CrossSectionChannel &ch,
                                         FitFrame &frame) const;
  // The "#times" scale text and the legend's width in pixels from the
  // full label list.
  void FitLegendWidthPx(const ScaleFit &fs, const CrossSectionChannel &ch,
                        const FitComponents &comp, const TString &model_label,
                        Bool_t has_published, TString &scale_text,
                        Double_t &legend_width_px) const;
  // The canvas with its side-legend pad and the top panel: the frame, the
  // 3-sigma band, the scaled and unscaled sums, the per-exit components,
  // the published and measured points, and the preliminary stamp.
  void DrawFitTopPanel(const CrossSectionChannel &ch, const FitFrame &frame,
                       const TString &scale_text, Double_t legend_width_px,
                       TGraph *sum, TGraph *fit, TGraphErrors *band,
                       const FitComponents &comp, TGraphAsymmErrors *published,
                       TGraphAsymmErrors *measured, FitPanels &pads) const;
  // The pull panel: the zero and +-3 lines and the deviation points.
  void DrawPullPanel(const FitFrame &frame, TGraphAsymmErrors *deviation,
                     FitPanels &pads) const;
  // The "PRELIMINARY" stamp: red, bold, in the top-left corner just inside
  // the frame's margins; `pad` must be the current pad.
  static void StampPreliminary(const TPad *pad);

  static Long64_t ReadCount(TFile &f, const char *name, Bool_t &ok);
  static TGraph *Clipped(TGraph *g, Double_t e_lo, Double_t e_hi);
  static Double_t Interpolated(TGraph *g, Double_t e);
  static Double_t EffectiveEnergy(const TalysCurve *curve, Double_t e_out,
                                  Double_t e_in);
  static TCutG *ScaledCut(TCutG *cut, Double_t scale);
  static Double_t CountInCut(TH2F *scatter, TCutG *cut, Double_t scale);
  static Double_t Enclosed(Double_t nsigma);
  /// The 68.27 percent interval on the Poisson mean behind `count` events,
  /// as the distances below and above the count: Feldman-Cousins on the
  /// rounded count under FELDMAN_COUSINS_MAX_COUNT, sqrt(count) otherwise.
  static void PoissonInterval(Double_t count, Double_t &below, Double_t &above);
  // The cut-variation systematic on a strip's cross section [mb]: per
  // condition the larger change of tagged / denominator under its two
  // shifts, from the per-variant counts the cache carries, in quadrature;
  // `detail` lists them. `per_count` converts a count ratio to mb.
  Double_t CutVariation(Int_t reac, Double_t per_count, TString &detail) const;
  // The gas-pressure uncertainty on a point [mb]: relative, 1 / pressure.
  Double_t GasPressureSys(Double_t sigma) const;
  // Return the mean subtracted branching fraction and half its model spread;
  // `range` names the lowest and highest models and how many were used.
  static Double_t SubtractedFraction(const std::vector<TalysCurve> &talys,
                                     const std::vector<TalysCurve> &talys_sub,
                                     Double_t e_out, Double_t e_in,
                                     Double_t &spread, TString &range);
  // Average a TALYS curve across a strip, zero below its threshold; covered
  // reports whether TALYS was run over the whole strip.
  static Double_t StripAverage(const TalysCurve &curve, Double_t e_out,
                               Double_t e_in, Bool_t &covered);

  TFile *cache_ = nullptr;
  Long64_t n_seen_ = 0, n_beam_ = 0;
  Double_t n_gas_ = 0.0, areal_ = 0.0;
  Double_t dE_[18], e_strip0_ = 0.0, cm_frac_ = 0.0, e_mid_[17];
  // How the beam simulation's stopping was computed, for a prediction's
  // legend ("SRIM", "catima", "catima/SRIM mean"); empty when unrecorded.
  TString beam_stopping_;
  std::vector<TString> talys_labels_;
  std::vector<std::map<std::pair<Int_t, Int_t>, TGraph *>> talys_raw_;
  // The subtraction grid's runs (g0, g1, ...), when one is configured.
  std::vector<TString> talys_grid_labels_;
  std::vector<std::map<std::pair<Int_t, Int_t>, TGraph *>> talys_grid_raw_;
};

#endif
