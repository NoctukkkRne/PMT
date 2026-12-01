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
#include "TText.h"

namespace cfg = parameters;

namespace pulse_counting {
struct GroupWaveforms {
  Long64_t events = 0;
  std::array<std::vector<double>, 2> delays;
};

namespace {
struct Input {
  std::unique_ptr<TFile> file;
  TTree *tree = nullptr;
  std::vector<int> *waveform = nullptr;

  explicit Input(const std::filesystem::path &path)
      : file(TFile::Open(path.c_str(), "READ")) {
    if (!file || file->IsZombie()) {
      throw std::runtime_error("Cannot open " + path.string());
    }
    file->GetObject("Event", tree);
    if (!tree || tree->SetBranchAddress("Waveform", &waveform) < 0) {
      throw std::runtime_error("Missing Event/Waveform in " + path.string());
    }
  }

  ~Input() {
    if (tree) {
      tree->ResetBranchAddresses();
    }
    delete waveform;
  }

  void read(Long64_t entry) {
    if (tree->GetEntry(entry) <= 0 || !waveform ||
        waveform->size() != cfg::kWaveformSamples) {
      throw std::runtime_error("Invalid waveform at entry " +
                               std::to_string(entry));
    }
  }
};

// Match Analysis.cc's two-pass baseline and negative-pulse thresholds.
// Invalid timing events are excluded rather than assigned a delay of zero.
bool pulseDelay(const std::vector<int> &waveform, int trigger, int tmin,
                int tmax, double &delay) {
  const int peak = std::min_element(waveform.begin(), waveform.end()) -
                   waveform.begin();
  std::array<bool, cfg::kWaveformSamples> selected{};
  for (int i = std::max(peak + cfg::kBaselineBefore.low, 0);
       i < std::max(peak + cfg::kBaselineBefore.high, 0); ++i) {
    selected[i] = true;
  }
  for (int i = std::min(peak + cfg::kBaselineAfter.low, cfg::kWaveformSamples);
       i < std::min(peak + cfg::kBaselineAfter.high, cfg::kWaveformSamples);
       ++i) {
    selected[i] = true;
  }

  const auto baseline = [&]() {
    double sum = 0.0;
    int count = 0;
    for (int i = 0; i < cfg::kWaveformSamples; ++i) {
      if (selected[i]) {
        sum += waveform[i];
        ++count;
      }
    }
    return count ? sum / count : std::nan("");
  };
  const double initial = baseline();
  for (int i = 0; i < cfg::kWaveformSamples; ++i) {
    if (initial - waveform[i] > cfg::kBaselineThreshold) {
      for (int j = std::max(i - cfg::kBaselineExclusionRadius, 0);
           j <= std::min(i + cfg::kBaselineExclusionRadius,
                         cfg::kWaveformSamples - 1);
           ++j) {
        selected[j] = false;
      }
    }
  }
  const double level = baseline();
  if (!std::isfinite(level) || level - waveform[peak] < cfg::kPulseThreshold) {
    return false;
  }

  const int begin = trigger + tmin;
  const int end = trigger + tmax;
  if (begin < 0 || end > cfg::kWaveformSamples || begin >= end) {
    return false;
  }
  const int minimum =
      std::min_element(waveform.begin() + begin, waveform.begin() + end) -
      waveform.begin();
  const double amplitude = level - waveform[minimum];
  if (amplitude < cfg::kPulseThreshold) {
    return false;
  }
  for (int i = minimum; i >= begin; --i) {
    if (level - waveform[i] < cfg::kTimingFraction * amplitude) {
      delay = i - trigger;
      return true;
    }
  }
  return false;
}

// Draw the data without fill and mark the integer counting-window edges.
void drawWindow(TH1D &histogram, TF1 &gaussian,
                const ChannelResult &result,
                const std::string &name, Long64_t events,
                const std::filesystem::path &plotPath) {
  const int low = result.signalLow;
  const int high = result.signalHigh;
  TCanvas canvas((name + "_canvas").c_str(), name.c_str(), 1200, 800);
  histogram.SetTitle((name + ";Tr - Tt [ns];Entries").c_str());
  histogram.SetStats(kFALSE);
  histogram.SetLineColor(kBlack);
  histogram.SetLineWidth(2);
  histogram.SetFillStyle(0);
  histogram.SetFillColor(0);
  const auto window =
      cfg::kChannelWindows[name.find("_ch2") != std::string::npos ? 1 : 0];
  histogram.GetXaxis()->SetRangeUser(
      std::min(double(window.low),
               result.backgroundLow - cfg::kPlotTimePadding),
      std::max(double(window.high),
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
  auto pdfPath = plotPath;
  pdfPath.replace_extension(".pdf");
  canvas.SaveAs(pdfPath.c_str());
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
                          const std::filesystem::path &plotPath) {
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
    drawWindow(histogram, gaussian, result, name, events, plotPath);
  }
  return result;
}

namespace {
using InputFiles = std::array<std::filesystem::path, 3>;

InputFiles groupFiles(const GroupInput &group) {
  InputFiles files;
  for (int channel = 0; channel < 3; ++channel) {
    char filename[32];
    std::snprintf(filename, sizeof(filename), "PMT%02d_ch%d.root", group.pmt,
                  channel);
    files[channel] = group.directory / filename;
  }
  return files;
}

bool sameInputs(const InputFiles &a, const InputFiles &b) {
  for (int channel = 0; channel < 3; ++channel) {
    if (!identicalFiles(a[channel], b[channel])) {
      return false;
    }
  }
  return true;
}

std::shared_ptr<const GroupWaveforms> readWaveforms(const InputFiles &files) {
  // ROOT directories are thread-local after EnableThreadSafety(). Each worker
  // owns its TFiles, TTrees, branch buffers, and extracted delay vectors.
  TDirectory::TContext context(nullptr);
  Input trigger(files[0]), ch1(files[1]), ch2(files[2]);
  auto data = std::make_shared<GroupWaveforms>();
  data->events = trigger.tree->GetEntries();
  if (data->events <= 0 || ch1.tree->GetEntries() != data->events ||
      ch2.tree->GetEntries() != data->events) {
    throw std::runtime_error(files[0].string() +
                             ": empty or mismatched channel event counts");
  }

  for (Long64_t entry = 0; entry < data->events; ++entry) {
    trigger.read(entry);
    double baseline = 0.0;
    for (int i = 0; i < cfg::kTriggerBaselineSamples; ++i) {
      baseline += trigger.waveform->at(i);
    }
    baseline /= cfg::kTriggerBaselineSamples;
    int tt = -1;
    for (int i = 0; i < cfg::kWaveformSamples; ++i) {
      if (trigger.waveform->at(i) > baseline + cfg::kTriggerThreshold) {
        tt = i;
        break;
      }
    }
    if (tt < 0) {
      continue;
    }
    ch1.read(entry);
    ch2.read(entry);
    double delay;
    // The configured search windows must include both background sidebands.
    const auto ch1Window = cfg::kChannelWindows[0];
    const auto ch2Window = cfg::kChannelWindows[1];
    if (pulseDelay(*ch1.waveform, tt, ch1Window.low, ch1Window.high, delay)) {
      data->delays[0].push_back(delay);
    }
    if (pulseDelay(*ch2.waveform, tt, ch2Window.low, ch2Window.high, delay)) {
      data->delays[1].push_back(delay);
    }
  }
  return data;
}

GroupCounts fitGroup(const GroupInput &group, const GroupWaveforms &data) {
  char prefix[16];
  std::snprintf(prefix, sizeof(prefix), "PMT%02d", group.pmt);
  const auto &directory = group.directory;
  const auto &figureDirectory = group.figures;
  GroupCounts result;
  result.events = data.events;
  for (int channel = 0; channel < 2; ++channel) {
    const std::string base = std::string(prefix) + "_ch" +
                             std::to_string(channel + 1);
    const std::string phi = directory.filename().string();
    const bool hasPhi =
        phi.size() == 3 &&
        phi.find_first_not_of("0123456789") == std::string::npos;
    const std::string name = hasPhi ? "Phi" + phi + "_" + base : base;
    result.channels[channel] = countWindow(
        data.delays[channel], name, result.events,
        figureDirectory / (base + ".pdf"));
    const auto &fit = result.channels[channel];
    const auto window = cfg::kChannelWindows[channel];
    if (fit.backgroundLow < window.low || fit.backgroundHigh > window.high) {
      throw std::runtime_error("Sidebands exceed waveform search window for " +
                               name + "; widen the extraction window");
    }
  }
  return result;
}
} // namespace

std::vector<GroupCounts> countGroups(const std::vector<GroupInput> &groups) {
  ROOT::EnableThreadSafety();
  std::vector<InputFiles> files;
  for (const auto &group : groups) {
    if (group.pmt < 1 || group.pmt > 10) {
      throw std::runtime_error("PMT index must be between 1 and 10");
    }
    files.push_back(groupFiles(group));
  }

  // Visit all PMT01 groups first, so worker 0 owns their shared example data.
  // Compare all three files; unrelated acquisitions never share delays.
  std::vector<std::size_t> order(groups.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) {
    return groups[a].pmt < groups[b].pmt;
  });
  std::vector<std::size_t> representatives;
  std::vector<std::size_t> source(groups.size());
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
                              std::shared_ptr<const GroupWaveforms>>;
  std::array<std::future<std::vector<Extracted>>, 10> workers;
  for (int worker = 0; worker < 10; ++worker) {
    const auto jobs = std::count_if(
        representatives.begin(), representatives.end(), [&](auto index) {
          return groups[index].pmt == worker + 1;
        });
    std::printf("Worker %d: PMT%02d, %zu unique waveform groups\n", worker,
                worker + 1, std::size_t(jobs));
    workers[worker] = std::async(std::launch::async, [&, worker] {
      std::vector<Extracted> extracted;
      for (std::size_t index : representatives) {
        if (groups[index].pmt == worker + 1) {
          extracted.emplace_back(index, readWaveforms(files[index]));
        }
      }
      return extracted;
    });
  }

  std::vector<std::shared_ptr<const GroupWaveforms>> extracted(groups.size());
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

  // ROOT graphics and fitting use global state and stay on the main thread.
  std::vector<GroupCounts> results;
  for (std::size_t index = 0; index < groups.size(); ++index) {
    results.push_back(fitGroup(groups[index], *extracted[source[index]]));
  }
  return results;
}

GroupCounts GroupCounter::count(
    const std::filesystem::path &directory, int pmt,
    const std::filesystem::path &figureDirectory) {
  const GroupInput group{pmt, directory, figureDirectory};
  const auto files = groupFiles(group);
  if (!waveforms_ || !sameInputs(files, previousFiles_)) {
    waveforms_ = readWaveforms(files);
    previousFiles_ = files;
  }
  return fitGroup(group, *waveforms_);
}

GroupCounts countGroup(const std::filesystem::path &directory, int pmt,
                       const std::filesystem::path &figureDirectory) {
  GroupCounter counter;
  return counter.count(directory, pmt, figureDirectory);
}
} // namespace pulse_counting
