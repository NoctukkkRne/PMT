#pragma once

#include <array>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "RtypesCore.h"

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

struct GroupCounts {
  Long64_t events = 0;
  std::array<ChannelResult, 2> channels;
};

// Round the configured signal/sideband sigma limits to integer bin edges.
// Subtract the sideband density scaled by the actual integer signal width.
// A nonempty plot path also writes a PDF diagnostic figure.
ChannelResult countWindow(const std::vector<double> &delays,
                          const std::string &name, Long64_t events,
                          const std::filesystem::path &plotPath = {});

struct GroupInput {
  int pmt;
  std::filesystem::path directory;
  std::filesystem::path figures;
};

// Ten workers, indexed by PMT-1, extract unique inputs. Identical inputs share
// immutable delays. Fits and PDFs stay on the calling thread.
std::vector<GroupCounts> countGroups(const std::vector<GroupInput> &groups);

struct GroupWaveforms;

// Reuse extracted delays only when all three inputs match byte for byte.
// Plotting and fitting still run separately for every PMT/phi group.
class GroupCounter {
public:
  GroupCounts count(const std::filesystem::path &directory, int pmt,
                    const std::filesystem::path &figureDirectory);

private:
  std::array<std::filesystem::path, 3> previousFiles_;
  std::shared_ptr<const GroupWaveforms> waveforms_;
};

// Extract delays from synchronized raw ch0/ch1/ch2 waveform files.
GroupCounts countGroup(const std::filesystem::path &directory, int pmt,
                       const std::filesystem::path &figureDirectory);
} // namespace pulse_counting
