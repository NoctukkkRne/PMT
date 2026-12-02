#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "AngularPlot.h"
#include "Parameters.h"
#include "TFile.h"
#include "TROOT.h"
#include "TTree.h"

// Fractional color scale: -0.40 to 0.40 displays -40% to +40%.
const double DeviationMin = -0.40, DeviationMax = 0.40;
const double PhiXOffset = 0.05; // Spacing between phi curves at each PMT.

void DrawPDE(const std::filesystem::path &measPath,
             const std::filesystem::path &caliPath,
             const std::filesystem::path &outputDirectory) {
  TFile cali(caliPath.c_str()), meas(measPath.c_str());
  auto *ct = cali.Get<TTree>("Calibration");
  auto *mt = meas.Get<TTree>("Measurement");
  if (!ct || !mt) throw std::runtime_error("Cannot read Calibration or Measurement tree");

  std::map<int, double> calibration;
  ct->SetEstimate(ct->GetEntries() + 1);
  if (ct->Draw("Theta:RelativePDE", "", "goff") <= 0)
    throw std::runtime_error("No calibration ratios found");
  for (Long64_t i = 0; i < ct->GetSelectedRows(); ++i)
    calibration[int(ct->GetV1()[i])] = ct->GetV2()[i];

  struct Point { int phi, theta; double ratio; };
  std::vector<Point> points;
  double mean = 0;
  mt->SetEstimate(mt->GetEntries() + 1);
  if (mt->Draw("Phi:Theta:RelativePDE", "", "goff") <= 0)
    throw std::runtime_error("No measurement ratios found");
  for (Long64_t i = 0; i < mt->GetSelectedRows(); ++i) {
    const int phi = mt->GetV1()[i], theta = mt->GetV2()[i];
    const auto angle = std::find(parameters::kPhiAngles.begin(), parameters::kPhiAngles.end(), phi);
    if (angle == parameters::kPhiAngles.end() ||
        !parameters::kPhiReady[angle - parameters::kPhiAngles.begin()]) continue;
    const double ratio = mt->GetV3()[i] / calibration[theta];
    if (theta < 0 || theta > 90 || theta % 10 != 0 || phi < 0 || phi >= 360 || !std::isfinite(ratio) || ratio <= 0) {
      throw std::runtime_error("Invalid ratio or missing calibration for theta=" + std::to_string(theta));
    }
    points.push_back({phi, theta, ratio});
    mean += ratio;
  }
  if (points.empty()) throw std::runtime_error("No measurement points at ready phi angles");
  mean /= points.size(); // Equal weight per ready measurement point.

  std::vector<angular_plot::Point> values;
  for (const auto &point : points)
    values.push_back({point.phi, point.theta, 100 * (point.ratio / mean - 1)});
  angular_plot::draw(values, outputDirectory, "PDE", "Relative deviation [%]",
                     100 * DeviationMin, 100 * DeviationMax, PhiXOffset);
}

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "Usage: ./bin/DrawPDE <Meas_dataset> <Cali_dataset>\n");
    return 1;
  }
  try {
    const std::filesystem::path measurement = argv[1], calibration = argv[2];
    for (const auto &dataset : {measurement, calibration})
      if (dataset.empty() || dataset != dataset.filename() || dataset == "." || dataset == "..")
        throw std::runtime_error("Provide dataset names, e.g. Meas_20261111 Cali_20261115");
    const std::filesystem::path output = "data_out/figures";
    if (!std::filesystem::is_directory(output))
      throw std::runtime_error("Create data_out/figures before running DrawPDE");
    gROOT->SetBatch(kTRUE);
    DrawPDE(std::filesystem::path("data_out") / measurement / "PDE/CalRatio.root",
            std::filesystem::path("data_out") / calibration / "PDE/CalRatio.root",
            output);
  } catch (const std::exception &error) {
    std::fprintf(stderr, "DrawPDE failed: %s\n", error.what());
    return 1;
  }
  return 0;
}
