#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Parameters.h"
#include "PulseCounting.h"

#include "TFile.h"
#include "TROOT.h"
#include "TTree.h"

namespace {
struct RatioRow {
  int phi = 0;
  int theta = 0;
  pulse_counting::GroupResult values;
};
} // namespace

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "Usage: ./bin/PDEAnalysis Cali|Meas <dataset>\n");
    return 1;
  }
  gROOT->SetBatch(kTRUE);
  try {
    const std::string mode = argv[1];
    const std::filesystem::path dataset = argv[2];
    if (mode != "Cali" && mode != "Meas")
      throw std::runtime_error("Mode must be Cali or Meas");
    if (dataset.empty() || dataset != dataset.filename() || dataset == "." || dataset == "..")
      throw std::runtime_error("Provide a dataset name, e.g. Cali_20261115");
    const bool measurement = mode == "Meas";
    const auto datasetDirectory = std::filesystem::path("data_out") / dataset;
    const auto input = datasetDirectory / "PreAnalysis";
    const auto outputDirectory = datasetDirectory / "PDE";
    struct Group {
      int phi;
      int pmt;
      pulse_counting::ChannelFiles files;
      std::string label;
      std::filesystem::path plots;
    };
    std::vector<Group> groups;

    const auto addGroups = [&](const std::string &phiPrefix, int phi) {
      for (int pmt = 1; pmt <= 10; ++pmt) {
        char angle[16];
        std::snprintf(angle, sizeof(angle), "Theta%03d", 100 - 10 * pmt);
        const std::string prefix = phiPrefix + angle;
        groups.push_back({phi, pmt,
                          {input / (prefix + "_ch1.root"),
                           input / (prefix + "_ch2.root")},
                          prefix, outputDirectory});
      }
    };
    if (measurement) {
      // Only ready angles contribute groups and combined output entries.
      for (std::size_t i = 0; i < parameters::kPhiAngles.size(); ++i) {
        const int phi = parameters::kPhiAngles[i];
        if (!parameters::kPhiReady[i]) {
          std::printf("Skipping Phi%03d: not ready\n", phi);
          continue;
        }
        char prefix[16];
        std::snprintf(prefix, sizeof(prefix), "Phi%03d_", phi);
        addGroups(prefix, phi);
      }
    } else {
      addGroups("", 0);
    }

    std::vector<pulse_counting::ChannelFiles> inputs;
    for (const auto &group : groups) inputs.push_back(group.files);
    pulse_counting::PulseCounter counter(inputs);
    std::vector<RatioRow> results;
    for (const auto &group : groups) {
      const auto result = counter.analyze(group.files[0], group.files[1],
                                         group.plots, group.label);
      results.push_back({group.phi, 100 - 10 * group.pmt, result});
      std::printf("%s: ch1=%.3f ch2=%.3f RelativePDE=%.8f\n",
                  group.label.c_str(), result.countCh1, result.countCh2,
                  result.relativePDE);
    }

    // Store one combined row per PMT group.
    std::filesystem::create_directories(outputDirectory);
    const auto outputPath = outputDirectory / "CalRatio.root";
    TFile output(outputPath.c_str(), "RECREATE");
    if (output.IsZombie()) {
      throw std::runtime_error("Cannot create " + outputPath.string());
    }
    TTree tree(measurement ? "Measurement" : "Calibration",
               "Background-subtracted pulse-count ratio: ch1 / ch2");
    RatioRow row;
    if (measurement) tree.Branch("Phi", &row.phi, "Phi/I");
    tree.Branch("Theta", &row.theta, "Theta/I");
    tree.Branch("Events", &row.values.events, "Events/L");
    tree.Branch("CountCh1", &row.values.countCh1, "CountCh1/D");
    tree.Branch("CountCh2", &row.values.countCh2, "CountCh2/D");
    tree.Branch("RelativePDE", &row.values.relativePDE, "RelativePDE/D");
    for (const auto &result : results) {
      row = result;
      if (tree.Fill() < 0) {
        throw std::runtime_error("Cannot fill ratio tree");
      }
    }
    if (tree.Write() <= 0) {
      throw std::runtime_error("Cannot write ratio tree");
    }
    std::ofstream csv(outputDirectory / "CalRatio.csv");
    if (!csv) {
      throw std::runtime_error("Cannot create results CSV");
    }
    if (measurement) csv << "Phi,";
    csv << "Theta,Events,CountCh1,CountCh2,RelativePDE\n";
    csv.precision(17);
    for (const auto &result : results) {
      if (measurement) csv << result.phi << ',';
      csv << result.theta << ',' << result.values.events << ','
          << result.values.countCh1 << ',' << result.values.countCh2 << ','
          << result.values.relativePDE << '\n';
    }
    if (!csv) {
      throw std::runtime_error("Cannot write results CSV");
    }
    std::printf("Saved %s (%zu PMT groups)\n", outputPath.c_str(),
                results.size());
  } catch (const std::exception &error) {
    std::fprintf(stderr, "Ratio analysis failed: %s\n", error.what());
    return 1;
  }
  return 0;
}
