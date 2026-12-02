#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <stdexcept>
#include <vector>

#include "AngularPlot.h"
#include "Parameters.h"
#include "TFile.h"
#include "TROOT.h"
#include "TTree.h"

// Absolute ch1 FWHM in ns; no normalization or calibration correction.
const double TTSMin = 0.0, TTSMax = 8.0;
const double PhiXOffset = 0.05;

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "Usage: ./bin/DrawTTS <Meas_dataset>\n");
    return 1;
  }
  try {
    const std::filesystem::path dataset = argv[1];
    if (dataset.empty() || dataset != dataset.filename() || dataset == "." || dataset == "..")
      throw std::runtime_error("Provide a measurement dataset name, e.g. Meas_20261111");
    const std::filesystem::path output = "data_out/figures";
    if (!std::filesystem::is_directory(output))
      throw std::runtime_error("Create data_out/figures before running DrawTTS");
    gROOT->SetBatch(kTRUE);
    TFile input((std::filesystem::path("data_out") / dataset / "TTS/TTS.root").c_str());
    auto *tree = input.Get<TTree>("Measurement");
    if (!tree) throw std::runtime_error("Cannot read TTS Measurement tree");
    tree->SetEstimate(tree->GetEntries() + 1);
    if (tree->Draw("Phi:Theta:TTS:TTSError", "", "goff") <= 0)
      throw std::runtime_error("No TTS measurements found");
    std::vector<angular_plot::Point> points;
    for (Long64_t i = 0; i < tree->GetSelectedRows(); ++i) {
      const int phi = tree->GetV1()[i], theta = tree->GetV2()[i];
      const auto angle = std::find(parameters::kPhiAngles.begin(), parameters::kPhiAngles.end(), phi);
      if (angle == parameters::kPhiAngles.end() ||
          !parameters::kPhiReady[angle - parameters::kPhiAngles.begin()]) continue;
      const double tts = tree->GetV3()[i], error = tree->GetV4()[i];
      if (theta < 0 || theta > 90 || theta % 10 || !std::isfinite(tts) ||
          tts <= 0 || !std::isfinite(error) || error < 0)
        throw std::runtime_error("Invalid TTS value or position");
      points.push_back({phi, theta, tts, error});
    }
    angular_plot::draw(points, output, "TTS", "TTS (FWHM) [ns]",
                       TTSMin, TTSMax, PhiXOffset);
  } catch (const std::exception &error) {
    std::fprintf(stderr, "DrawTTS failed: %s\n", error.what());
    return 1;
  }
  return 0;
}
