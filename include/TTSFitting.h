#pragma once
#include <array>
#include <filesystem>
#include <string>
#include <vector>
#include "RtypesCore.h"

namespace tts_fitting {
struct Result {
  double mean = 0, sigma = 0, sigmaError = 0, chi2 = 0;
  int ndf = 0;
  std::array<double, 10> parameters{}, errors{};
};
// Legacy model and eight starting seeds. TTS is the main Gaussian's FWHM.
Result fit(const std::vector<double> &delays, const std::string &label,
           Long64_t events, const std::filesystem::path &plotPath);
} // namespace tts_fitting
