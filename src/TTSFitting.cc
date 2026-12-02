#include "TTSFitting.h"
#include "Parameters.h"
#include "Function.h"
#include "jinpingStyle.h"

#include <cmath>
#include <algorithm>
#include <cstdio>
#include <vector>
#include <limits>
#include <stdexcept>
#include "TCanvas.h"
#include "TF1.h"
#include "TFitResultPtr.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TPaveText.h"
#include "TString.h"
#include "TText.h"

namespace cfg = parameters;
namespace tts_fitting {
namespace {
double mainPeak(double *x, double *p) { return Gaus(x[0], p); }
double earlyPeak(double *x, double *p) {
  double values[] = {p[3], p[1] - p[4], p[5]};
  return Gaus(x[0], values);
}
double background(double *, double *p) { return p[6]; }
double tail(double *x, double *p) {
  const double start = p[1] + cfg::kTTSTailStartSigma * p[2];
  return x[0] > start ? p[7] * std::exp(-(x[0] - start) / p[8]) + p[9] : 0.;
}
double total(double *x, double *p) {
  return mainPeak(x, p) + earlyPeak(x, p) + background(x, p) + tail(x, p);
}
} // namespace

Result fit(const std::vector<double> &delays, const std::string &label,
           Long64_t events, const std::filesystem::path &plotPath) {
  if (delays.empty()) throw std::runtime_error("No valid ch1 pulses for " + label);
  const int low = cfg::kTTSFitWindow.low, high = cfg::kTTSFitWindow.high;
  const int bins = high - low; // Preserve the legacy one-ns bins and half-bin offset.
  TH1D histogram((label + "_tts_hist").c_str(), ";Tr - Tt [ns];Entries", bins, low, high);
  histogram.SetDirectory(nullptr);
  for (double delay : delays) histogram.Fill(delay + .5);
  if (histogram.Integral() <= 0) throw std::runtime_error("No pulses in TTS fit window for " + label);
  TF1 model((label + "_tts_model").c_str(), total, low, high, 10);
  const char *names[] = {"A1", "mu1", "sigma1", "A2", "dmu12", "sigma2", "B4", "A3", "tau", "B3"};
  for (int i = 0; i < 10; ++i) {
    model.SetParName(i, names[i]);
    model.SetParLimits(i, cfg::kTTSParameterBounds[i][0], cfg::kTTSParameterBounds[i][1]);
  }
  const double peak = histogram.GetBinCenter(histogram.GetMaximumBin());
  const double peakHeight = histogram.GetMaximum();
  std::vector<double> edges;
  for (int i = 1; i <= bins; ++i)
    if (i <= 5 || i > bins - 5) edges.push_back(histogram.GetBinContent(i));
  std::sort(edges.begin(), edges.end());
  const double backgroundLevel = std::max(1., (edges[(edges.size() - 1) / 2] + edges[edges.size() / 2]) / 2.);
  const double signalArea = std::max(peakHeight, histogram.Integral() - bins * backgroundLevel);
  if (cfg::kTTSAutoInitialize) {
    model.SetParLimits(0, cfg::kTTSMainAreaMinFactor * signalArea,
                          cfg::kTTSMainAreaMaxFactor * signalArea);
    model.SetParLimits(1, std::max(double(low), peak - cfg::kTTSMeanHalfWidth),
                          std::min(double(high), peak + cfg::kTTSMeanHalfWidth));
    model.SetParLimits(3, 1.e-6, cfg::kTTSEarlyAreaMaxFactor * signalArea);
    model.SetParLimits(6, 0., cfg::kTTSBackgroundMaxFactor * backgroundLevel);
    model.SetParLimits(7, 0., cfg::kTTSTailMaxPeakFactor * peakHeight);
    model.SetParLimits(9, 0., cfg::kTTSBackgroundMaxFactor * backgroundLevel);
  }
  Result result;
  result.chi2 = std::numeric_limits<double>::infinity();
  for (const auto &seed : cfg::kTTSFitSeeds) {
    // A previous retry may have fixed a vanishing tail's unidentifiable parameters.
    for (int i : {7, 8, 9}) {
      model.ReleaseParameter(i);
      double upper = cfg::kTTSParameterBounds[i][1];
      double lower = cfg::kTTSParameterBounds[i][0];
      if (cfg::kTTSAutoInitialize && i == 7) upper = cfg::kTTSTailMaxPeakFactor * peakHeight;
      if (cfg::kTTSAutoInitialize && i == 9) upper = cfg::kTTSBackgroundMaxFactor * backgroundLevel;
      model.SetParLimits(i, lower, upper);
    }
    auto initial = seed;
    if (cfg::kTTSAutoInitialize) {
      initial[0] *= signalArea / 8.5e4;
      initial[1] += peak - 200.;
      initial[3] *= signalArea / 8.5e4;
      initial[6] *= backgroundLevel / 5.;
      initial[7] *= peakHeight / 3.e4;
      initial[9] *= backgroundLevel / 5.;
    }
    model.SetParameters(initial.data());
    // Do not reuse minimizer step sizes left by a previous seed.
    const double steps[] = {.01 * signalArea, .01, .01, .01 * signalArea,
                            .05, .05, .05 * backgroundLevel,
                            .01 * peakHeight, .1, .05 * backgroundLevel};
    for (int i = 0; i < 10; ++i) model.SetParError(i, steps[i]);
    TFitResultPtr fitted = histogram.Fit(&model, "Q0RNS");
    // If its amplitude vanishes, tau cannot be measured and makes the covariance
    // singular. Remove only this zero contribution, then refit the same model.
    if (int(fitted) != 0 && model.GetParameter(7) < 1.e-4 * peakHeight) {
      model.FixParameter(7, 0.);
      model.FixParameter(8, seed[8]);
      if (model.GetParameter(9) < 1.e-4 * peakHeight) model.FixParameter(9, 0.);
      fitted = histogram.Fit(&model, "Q0RNS");
    }
    double chi2 = 0;
    for (int i = 1; i <= bins; ++i) {
      const double observed = histogram.GetBinContent(i);
      const double residual = model.Eval(histogram.GetBinCenter(i)) - observed;
      chi2 += residual * residual / (observed > 0 ? observed : 1.);
    }
    if (int(fitted) != 0 || !std::isfinite(chi2) || chi2 >= result.chi2) continue;
    result.chi2 = chi2;
    result.ndf = bins - model.GetNumberFreeParameters();
    for (int i = 0; i < 10; ++i) {
      result.parameters[i] = model.GetParameter(i);
      result.errors[i] = model.GetParError(i);
    }
  }
  if (!std::isfinite(result.chi2)) throw std::runtime_error("All TTS fit seeds failed for " + label);
  model.SetParameters(result.parameters.data());
  for (int i = 0; i < 10; ++i) model.SetParError(i, result.errors[i]);
  result.mean = result.parameters[1]; result.sigma = result.parameters[2];
  result.sigmaError = result.errors[2];
  if (!std::isfinite(result.sigma) || result.sigma <= 0 ||
      !std::isfinite(result.sigmaError) || result.sigmaError < 0)
    throw std::runtime_error("Invalid TTS width for " + label);

  if (result.chi2 / result.ndf > cfg::kTTSChi2Warning)
    std::fprintf(stderr, "Poor TTS model agreement for %s: chi2/NDF = %.2f/%d\n",
                 label.c_str(), result.chi2, result.ndf);
  jinpingStyle();
  TCanvas canvas((label + "_tts_canvas").c_str(), label.c_str(), 1400, 800);
  canvas.SetLogy();
  histogram.SetStats(false); histogram.SetLineColor(kBlack); histogram.SetFillStyle(0);
  const double logMinimum = std::log(histogram.GetMinimum(0.));
  const double logMaximum = std::log(histogram.GetMaximum());
  // Position the data extrema in log space, excluding empty bins.
  const double span = logMaximum > logMinimum
      ? (logMaximum - logMinimum) / (cfg::kTTSPlotMaxFraction - cfg::kTTSPlotMinFraction)
      : std::log(10.);
  const double minimumHeight = logMaximum > logMinimum
      ? cfg::kTTSPlotMinFraction
      : (cfg::kTTSPlotMinFraction + cfg::kTTSPlotMaxFraction) / 2;
  const double logLow = logMinimum - minimumHeight * span;
  histogram.SetMinimum(std::exp(logLow));
  histogram.SetMaximum(std::exp(logLow + span));
  histogram.Draw("hist");
  TF1 primary((label + "_primary").c_str(), mainPeak, low, high, 10);
  TF1 early((label + "_early").c_str(), earlyPeak, low, high, 10);
  TF1 constant((label + "_background").c_str(), background, low, high, 10);
  TF1 late((label + "_tail").c_str(), tail, low, high, 10);
  int color = 0;
  const int colors[] = {kBlue + 1, kMagenta + 1, kGreen + 2, kOrange + 7};
  for (auto *component : {&primary, &early, &constant, &late}) {
    component->SetParameters(result.parameters.data()); component->SetNpx(cfg::kGaussianPlotPoints);
    component->SetLineWidth(2); component->SetLineStyle(2); component->SetLineColor(colors[color++]);
    component->Draw("same");
  }
  model.SetNpx(cfg::kGaussianPlotPoints); model.SetLineWidth(3); model.SetLineColor(kRed);
  model.Draw("same");
  TLegend legend(.17, .62, .47, .88);
  legend.SetBorderSize(0); legend.SetFillStyle(0); legend.SetTextSize(.030);
  legend.AddEntry(&model, "Total", "l"); legend.AddEntry(&primary, "1. Channel mode", "l");
  legend.AddEntry(&early, "2. High kinetic energy mode", "l");
  legend.AddEntry(&late, "3. Surface mode", "l"); legend.AddEntry(&constant, "4. Dark noise", "l");
  legend.Draw();
  TPaveText text(.59, .49, .88, .89, "NDC");
  text.SetTextSize(.022); text.SetTextFont(gStyle->GetTextFont());
  text.SetFillStyle(0); text.SetBorderSize(0); text.SetTextAlign(12);
  const char *labels[] = {"A_{1}", "#mu_{1}", "#sigma_{1}", "A_{2}",
                          "#mu_{2} - #mu_{1}", "#sigma_{2}", "B_{4}",
                          "A_{3}", "#tau", "B_{3}"};
  for (int i : {0, 1, 2, 3, 4, 5, 7, 8, 9, 6}) {
    // The fitted parameter is mu1 - mu2; display the requested signed difference.
    const double value = i == 4 ? -result.parameters[i] : result.parameters[i];
    text.AddText(Form("%s = %.4g #pm %.3g", labels[i], value, result.errors[i]));
  }
  const double factor = 2 * std::sqrt(2 * std::log(2.));
  text.AddText(Form("TTS (FWHM) = %.3f #pm %.3f ns", factor * result.sigma, factor * result.sigmaError));
  text.AddText(Form("#chi^{2} / NDF = %.2f / %d", result.chi2, result.ndf));
  text.AddText(Form("Laser events = %lld", events)); text.Draw();
  TText group;
  group.SetTextSize(cfg::kGroupLabelTextSize); group.SetTextAlign(22);
  group.DrawTextNDC(cfg::kGroupLabelX, cfg::kGroupLabelY, label.c_str());
  std::filesystem::create_directories(plotPath.parent_path());
  auto path = plotPath; path.replace_extension("." + std::string(cfg::kPlotFormat));
  canvas.SaveAs(path.c_str());

  return result;
}
} // namespace tts_fitting
