#pragma once

#include <array>
#include <filesystem>
#include <memory>
#include <map>
#include <string>
#include <vector>

#include "RtypesCore.h"
#include "TTSFitting.h"

namespace pulse_counting {
struct ChannelResult {
  double count = 0.0; // Background-subtracted signal count; may be fractional.
  Long64_t rawCount = 0;
  Long64_t sidebandCount = 0;
  double background = 0.0;
  double backgroundDensity = 0.0; // Events per sample (1 sample = 1 ns).
  double mean = 0.0;
  double sigma = 0.0;
  // Integer bin edges; all windows include the lower edge, exclude the upper.
  int signalLow = 0;
  int signalHigh = 0;
  int backgroundLow = 0;
  int backgroundHigh = 0;
};

struct GroupResult {
  Long64_t events = 0;
  double countCh1 = 0.0;
  double countCh2 = 0.0;
  double relativePDE = 0.0; // Background-subtracted ch1 / ch2; no calibration applied.
};

struct TimingResult {
  Long64_t events = 0;
  tts_fitting::Result channel;
};

// Round the configured signal/sideband sigma limits to integer bin edges.
// Subtract the sideband density scaled by the actual integer signal width.
// A nonempty plot path writes a figure in Parameters.h's kPlotFormat. searchWindow is
// the extraction range recorded by PreAnalysis; empty uses current defaults.
ChannelResult countWindow(const std::vector<double> &delays,
                          const std::string &name, Long64_t events,
                          const std::filesystem::path &plotPath = {},
                          std::array<int, 2> searchWindow = {});

using ChannelFiles = std::array<std::filesystem::path, 2>;
struct GroupDelays;

class PulseCounter {
public:
  // Prefetch pairs with ten PMT workers; identical pairs share their delays.
  explicit PulseCounter(const std::vector<ChannelFiles> &inputs = {});

  // Fit and plot both channels, calculate net counts, and return ch1/ch2 PDE.
  // Call on the main thread because ROOT fitting/graphics use global state.
  GroupResult analyze(const std::filesystem::path &ch1,
                      const std::filesystem::path &ch2,
                      const std::filesystem::path &figureDirectory,
                      const std::string &label);

private:
  std::map<ChannelFiles, std::shared_ptr<const GroupDelays>> cache_;
};

struct ChannelDelays;
class TimingAnalyzer {
public:
  // Read ch1 inputs with ten workers. Fits and plots run on the main thread.
  explicit TimingAnalyzer(const std::vector<std::filesystem::path> &inputs);
  TimingResult analyze(const std::filesystem::path &ch1,
                       const std::filesystem::path &figureDirectory,
                       const std::string &label);
private:
  std::map<std::filesystem::path, std::shared_ptr<const ChannelDelays>> cache_;
};
} // namespace pulse_counting
