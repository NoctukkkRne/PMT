#include "PulseCounting.h"
#include "Parameters.h"
#include "jinpingStyle.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <future>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TDirectory.h"
#include "TFitResultPtr.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPaveText.h"
#include "TString.h"
#include "TTree.h"
#include "TParameter.h"
#include "TText.h"

namespace cfg = parameters;

namespace pulse_counting {
struct ChannelDelays {
  Long64_t events = 0;
  std::vector<double> delays;
  std::array<int, 2> searchWindow;
};
struct GroupDelays {
  Long64_t events = 0;
  std::array<std::vector<double>, 2> delays;
  std::array<std::array<int, 2>, 2> searchWindows;
};

namespace {
// Draw the data without fill and mark the integer counting-window edges.
void drawWindow(TH1D &histogram, TF1 &gaussian,
                const ChannelResult &result,
                const std::string &name, Long64_t events,
                const std::filesystem::path &plotPath,
                const std::array<int, 2> &searchWindow) {
  const int low = result.signalLow;
  const int high = result.signalHigh;
  TCanvas canvas((name + "_canvas").c_str(), name.c_str(), 1200, 800);
  histogram.SetTitle((name + ";Tr - Tt [ns];Entries").c_str());
  histogram.SetStats(kFALSE);
  histogram.SetLineColor(kBlack);
  histogram.SetLineWidth(2);
  histogram.SetFillStyle(0);
  histogram.SetFillColor(0);
  histogram.GetXaxis()->SetRangeUser(
      std::min(double(searchWindow[0]),
               result.backgroundLow - cfg::kPlotTimePadding),
      std::max(double(searchWindow[1]),
               result.backgroundHigh + cfg::kPlotTimePadding));
  histogram.SetMinimum(0.0);
  histogram.SetMaximum(histogram.GetMaximum() / cfg::kPlotPeakFraction);
  histogram.Draw("hist");
  gaussian.SetNpx(cfg::kGaussianPlotPoints);
  gaussian.SetLineColor(kRed);
  gaussian.SetLineWidth(3);
  gaussian.Draw("same");

  const double boundaryHeight =
      histogram.GetMaximum() * cfg::kWindowMarkerFraction;
  TLine left(low, 0.0, low, boundaryHeight);
  TLine right(high, 0.0, high, boundaryHeight);
  for (TLine *line : {&left, &right}) {
    line->SetLineColor(kBlue + 1);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw("same");
  }
  TLine outerLeft(result.backgroundLow, 0.0, result.backgroundLow,
                  boundaryHeight);
  TLine outerRight(result.backgroundHigh, 0.0, result.backgroundHigh,
                   boundaryHeight);
  for (TLine *line : {&outerLeft, &outerRight}) {
    line->SetLineColor(kGreen + 2);
    line->SetLineStyle(3);
    line->Draw("same");
  }
  TLegend legend(0.17, 0.73, 0.43, 0.88);
  legend.SetTextFont(gStyle->GetLegendFont());
  legend.SetTextSize(0.030);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetFillColor(0);
  legend.AddEntry(&left, "Sig. window", "l");
  legend.AddEntry(&outerLeft, "Bkg. window", "l");
  legend.AddEntry(&gaussian, "Gaussian fit", "l");
  legend.Draw();

  TPaveText text(0.46, 0.58, 0.81, 0.88, "NDC");
  text.SetTextFont(gStyle->GetTextFont());
  text.SetTextSize(0.030);
  text.SetFillStyle(0);
  text.SetFillColor(0);
  text.SetBorderSize(0);
  text.SetTextAlign(12);
  text.AddText(Form("Sig. window = [%d, %d)", low, high));
  text.AddText(Form("Bkg. window = [%d, %d), [%d, %d)",
                    result.backgroundLow, low, high, result.backgroundHigh));
  const int signalWidth = high - low;
  // Show observed counts in each window; subtraction is applied in the ratios.
  text.AddText(Form("Count in Sig. window = %lld (%d ns)", result.rawCount,
                    signalWidth));
  const int backgroundWidth = low - result.backgroundLow +
                              result.backgroundHigh - high;
  text.AddText(Form("Count in Bkg. window = %lld (%d ns)", result.sidebandCount,
                    backgroundWidth));
  text.AddText(Form("Laser events = %lld", events));
  const double fraction = events > 0 ? result.count / events : 0.0;
  text.AddText(Form("Trigger ratio = %.6f", fraction));
  text.Draw();

  // Center the group label at the configured normalized panel coordinates.
  TText label;
  label.SetTextFont(gStyle->GetTextFont());
  label.SetTextSize(cfg::kGroupLabelTextSize);
  label.SetTextAlign(22);
  label.DrawTextNDC(cfg::kGroupLabelX, cfg::kGroupLabelY, name.c_str());

  if (!plotPath.parent_path().empty()) {
    std::filesystem::create_directories(plotPath.parent_path());
  }
  auto outputPath = plotPath;
  outputPath.replace_extension("." + std::string(cfg::kPlotFormat));
  canvas.SaveAs(outputPath.c_str());
}

// Compare full contents; names, sizes, and ROOT UUIDs do not prove equality.
bool identicalFiles(const std::filesystem::path &a,
                    const std::filesystem::path &b) {
  if (b.empty() || std::filesystem::file_size(a) !=
                       std::filesystem::file_size(b)) {
    return false;
  }
  // Symbolic or hard links to the same file need no content scan.
  if (std::filesystem::equivalent(a, b)) {
    return true;
  }
  std::ifstream left(a, std::ios::binary), right(b, std::ios::binary);
  if (!left || !right) {
    throw std::runtime_error("Cannot compare input files");
  }
  std::vector<char> bufferLeft(1024 * 1024), bufferRight(bufferLeft.size());
  do {
    left.read(bufferLeft.data(), bufferLeft.size());
    right.read(bufferRight.data(), bufferRight.size());
    if (left.bad() || right.bad()) {
      throw std::runtime_error("Error comparing input files");
    }
    if (left.gcount() != right.gcount() ||
        !std::equal(bufferLeft.begin(), bufferLeft.begin() + left.gcount(),
                    bufferRight.begin())) {
      return false;
    }
  } while (left.gcount() != 0);
  return true;
}

} // namespace

ChannelResult countWindow(const std::vector<double> &delays,
                          const std::string &name, Long64_t events,
                          const std::filesystem::path &plotPath,
                          std::array<int, 2> searchWindow) {
  if (delays.empty()) {
    throw std::runtime_error("No valid pulses for " + name);
  }
  if (!plotPath.empty()) {
    // Initialize the repository style once, before creating plot objects.
    static bool styleInitialized = false;
    if (!styleInitialized) {
      jinpingStyle();
      styleInitialized = true;
    }
    gROOT->SetStyle("jinpingStyle");
  }
  TH1D histogram(name.c_str(), ";Tr - Tt [ns];Entries",
                 cfg::kDelayHistogramBins, cfg::kDelayHistogramLow,
                 cfg::kDelayHistogramHigh);
  histogram.SetDirectory(nullptr);
  for (double delay : delays) {
    histogram.Fill(delay);
  }
  const double peak = histogram.GetBinCenter(histogram.GetMaximumBin());
  TF1 gaussian((name + "_fit").c_str(), "gaus",
               peak - cfg::kFitHalfWidth, peak + cfg::kFitHalfWidth);
  const double peakHeight = histogram.GetMaximum();
  gaussian.SetParameters(peakHeight, peak, cfg::kInitialFitSigma);
  gaussian.SetParLimits(0, cfg::kFitAmplitudeMinFactor * peakHeight,
                        cfg::kFitAmplitudeMaxFactor * peakHeight);
  gaussian.SetParLimits(1, peak - cfg::kFitMeanHalfWidth,
                        peak + cfg::kFitMeanHalfWidth);
  gaussian.SetParLimits(2, cfg::kFitSigmaMin, cfg::kFitSigmaMax);
  // B preserves the explicit parameters and bounds for ROOT's predefined gaus.
  const TFitResultPtr fit = histogram.Fit(&gaussian, "BQ0RNS");
  ChannelResult result;
  result.mean = gaussian.GetParameter(1);
  result.sigma = std::abs(gaussian.GetParameter(2));
  if (int(fit) != 0 || !std::isfinite(result.mean) ||
      !std::isfinite(result.sigma) || result.sigma <= 0.0) {
    throw std::runtime_error("Timing fit failed for " + name);
  }
  // Outward rounding keeps the complete fitted windows on integer bin edges.
  // Half-open intervals prevent sharing events between signal and sidebands.
  result.signalLow = std::floor(result.mean - cfg::kSignalSigma * result.sigma);
  result.signalHigh = std::ceil(result.mean + cfg::kSignalSigma * result.sigma);
  result.backgroundLow =
      std::floor(result.mean - cfg::kBackgroundSigma * result.sigma);
  result.backgroundHigh =
      std::ceil(result.mean + cfg::kBackgroundSigma * result.sigma);
  const int signalWidth = result.signalHigh - result.signalLow;
  const int backgroundWidth = result.signalLow - result.backgroundLow +
                              result.backgroundHigh - result.signalHigh;
  if (signalWidth <= 0 || backgroundWidth <= 0) {
    throw std::runtime_error("Empty rounded counting window for " + name);
  }
  for (double delay : delays) {
    if (delay >= result.signalLow && delay < result.signalHigh) {
      ++result.rawCount;
    } else if (delay >= result.backgroundLow && delay < result.backgroundHigh) {
      ++result.sidebandCount;
    }
  }
  result.backgroundDensity = double(result.sidebandCount) / backgroundWidth;
  result.background = result.backgroundDensity * signalWidth;
  result.count = result.rawCount - result.background;
  if (!plotPath.empty()) {
    if (searchWindow[0] >= searchWindow[1]) {
      const auto window =
          cfg::kChannelWindows[name.find("_ch2") != std::string::npos ? 1 : 0];
      searchWindow = {window.low, window.high};
    }
    drawWindow(histogram, gaussian, result, name, events, plotPath, searchWindow);
  }
  return result;
}

namespace {
using InputFiles = ChannelFiles;

bool sameInputs(const InputFiles &a, const InputFiles &b) {
  for (int channel = 0; channel < 2; ++channel) {
    if (!identicalFiles(a[channel], b[channel])) {
      return false;
    }
  }
  return true;
}

std::shared_ptr<const ChannelDelays> readChannel(const std::filesystem::path &path) {
  TDirectory::TContext context(nullptr);
  auto data = std::make_shared<ChannelDelays>();
  TFile file(path.c_str(), "READ");
  TTree *tree = nullptr;
  file.GetObject("Event", tree);
  auto *low = file.Get<TParameter<int>>("SearchLow");
  auto *high = file.Get<TParameter<int>>("SearchHigh");
  if (file.IsZombie() || !tree ||
      !low || !high || low->GetVal() >= high->GetVal()) {
    throw std::runtime_error("Invalid PreAnalysis file: " + path.string());
  }
  data->searchWindow = {low->GetVal(), high->GetVal()};
  const auto events = tree->GetEntries();
  if (events <= 0) {
    throw std::runtime_error("Empty PreAnalysis file");
  }
  data->events = events;
  int tt = -1, tr = -1;
  bool valid = false;
  tree->SetBranchStatus("*", 0);
  for (const char *branch : {"Tt", "Tr", "ValidPulse"}) {
    tree->SetBranchStatus(branch, 1);
  }
  if (tree->SetBranchAddress("Tt", &tt) < 0 ||
      tree->SetBranchAddress("Tr", &tr) < 0 ||
      tree->SetBranchAddress("ValidPulse", &valid) < 0) {
    throw std::runtime_error("Missing timing branches in " + path.string());
  }
  for (Long64_t entry = 0; entry < events; ++entry) {
    if (tree->GetEntry(entry) <= 0) {
      throw std::runtime_error("Cannot read PreAnalysis event");
    }
    if (valid) {
      if (tt < 0 || tr < 0 || tr - tt < low->GetVal() || tr - tt >= high->GetVal()) {
        throw std::runtime_error("Invalid pulse timing in " + path.string());
      }
      data->delays.push_back(tr - tt);
    }
  }
  tree->ResetBranchAddresses();
  return data;
}

std::shared_ptr<const GroupDelays> readPreAnalysis(const InputFiles &files) {
  auto data = std::make_shared<GroupDelays>();
  for (int channel = 0; channel < 2; ++channel) {
    auto input = readChannel(files[channel]);
    if (channel && input->events != data->events)
      throw std::runtime_error("Mismatched PreAnalysis event counts");
    data->events = input->events;
    data->searchWindows[channel] = input->searchWindow;
    data->delays[channel] = input->delays;
  }
  return data;
}

} // namespace

PulseCounter::PulseCounter(const std::vector<ChannelFiles> &files) {
  ROOT::EnableThreadSafety();
  for (const auto &pair : files) {
    for (const auto &file : pair) {
      if (!std::filesystem::is_regular_file(file)) {
        throw std::runtime_error("Missing PreAnalysis input: " + file.string());
      }
    }
  }
  if (files.empty()) return;

  // Input order is PMT01..PMT10 within each phi angle.
  std::vector<std::size_t> order(files.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [](auto a, auto b) {
    return a % 10 < b % 10;
  });
  std::vector<std::size_t> representatives;
  std::vector<std::size_t> source(files.size());
  for (std::size_t index : order) {
    auto match = std::find_if(representatives.begin(), representatives.end(),
                              [&](auto other) {
      return sameInputs(files[index], files[other]);
    });
    if (match == representatives.end()) {
      representatives.push_back(index);
      source[index] = index;
    } else {
      source[index] = *match;
    }
  }

  using Extracted = std::pair<std::size_t,
                              std::shared_ptr<const GroupDelays>>;
  std::array<std::future<std::vector<Extracted>>, 10> workers;
  for (int worker = 0; worker < 10; ++worker) {
    const auto jobs = std::count_if(
        representatives.begin(), representatives.end(), [&](auto index) {
          return index % 10 == std::size_t(worker);
        });
    std::printf("Worker %d: PMT%02d, %zu unique PreAnalysis groups\n", worker,
                worker + 1, std::size_t(jobs));
    workers[worker] = std::async(std::launch::async, [&, worker] {
      std::vector<Extracted> extracted;
      for (std::size_t index : representatives) {
        if (index % 10 == std::size_t(worker)) {
          extracted.emplace_back(index, readPreAnalysis(files[index]));
        }
      }
      return extracted;
    });
  }

  std::vector<std::shared_ptr<const GroupDelays>> extracted(files.size());
  std::exception_ptr failure;
  for (auto &worker : workers) {
    try {
      for (auto &item : worker.get()) {
        extracted[item.first] = std::move(item.second);
      }
    } catch (...) {
      if (!failure) {
        failure = std::current_exception();
      }
    }
  }
  // Wait for every worker before propagating an error; partial batches are not
  // fitted or written. Async future destruction also joins on launch failure.
  if (failure) {
    std::rethrow_exception(failure);
  }

  for (std::size_t index = 0; index < files.size(); ++index) {
    cache_[files[index]] = extracted[source[index]];
  }
}

GroupResult PulseCounter::analyze(
    const std::filesystem::path &ch1, const std::filesystem::path &ch2,
    const std::filesystem::path &figureDirectory, const std::string &label) {
  const ChannelFiles files{ch1, ch2};
  auto &cached = cache_[files];
  if (!cached) cached = readPreAnalysis(files);
  const auto &data = *cached;
  std::array<ChannelResult, 2> channels;
  for (int channel = 0; channel < 2; ++channel) {
    const std::string name = label + "_ch" + std::to_string(channel + 1);
    channels[channel] = countWindow(
        data.delays[channel], name, data.events,
        figureDirectory / files[channel].stem(),
        data.searchWindows[channel]);
    const auto window = data.searchWindows[channel];
    if (channels[channel].backgroundLow < window[0] ||
        channels[channel].backgroundHigh > window[1]) {
      throw std::runtime_error("Sidebands exceed waveform search window for " +
                               name + "; widen the search window and rerun PreAnalysis");
    }
  }
  if (channels[1].count <= 0) {
    throw std::runtime_error("Nonpositive background-subtracted ch2 count in " + ch2.string());
  }
  return {data.events, channels[0].count, channels[1].count,
          channels[0].count / channels[1].count};
}
TimingAnalyzer::TimingAnalyzer(const std::vector<std::filesystem::path> &files) {
  ROOT::EnableThreadSafety();
  std::vector<std::size_t> representatives, source(files.size());
  for (std::size_t i = 0; i < files.size(); ++i) {
    if (!std::filesystem::is_regular_file(files[i]))
      throw std::runtime_error("Missing ch1 PreAnalysis input: " + files[i].string());
    auto match = std::find_if(representatives.begin(), representatives.end(), [&](auto j) {
      return identicalFiles(files[i], files[j]);
    });
    if (match == representatives.end()) { representatives.push_back(i); source[i] = i; }
    else source[i] = *match;
  }
  using Extracted = std::pair<std::size_t, std::shared_ptr<const ChannelDelays>>;
  std::array<std::future<std::vector<Extracted>>, 10> workers;
  for (int worker = 0; worker < 10; ++worker) {
    workers[worker] = std::async(std::launch::async, [&, worker] {
      std::vector<Extracted> result;
      for (auto i : representatives)
        if (i % 10 == std::size_t(worker)) result.emplace_back(i, readChannel(files[i]));
      return result;
    });
  }
  std::vector<std::shared_ptr<const ChannelDelays>> data(files.size());
  std::exception_ptr failure;
  for (auto &worker : workers) {
    try {
      for (auto &item : worker.get()) data[item.first] = std::move(item.second);
    } catch (...) { if (!failure) failure = std::current_exception(); }
  }
  if (failure) std::rethrow_exception(failure);
  for (std::size_t i = 0; i < files.size(); ++i) cache_[files[i]] = data[source[i]];
}

TimingResult TimingAnalyzer::analyze(const std::filesystem::path &ch1,
                                    const std::filesystem::path &figureDirectory,
                                    const std::string &label) {
  auto &cached = cache_[ch1];
  if (!cached) cached = readChannel(ch1);
  const auto &data = *cached;
  auto channel = tts_fitting::fit(data.delays, label + "_ch1", data.events,
                                 figureDirectory / ch1.stem());
  return {data.events, channel};
}
} // namespace pulse_counting
