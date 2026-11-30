#include <array>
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
  int pmt = 0;
  Long64_t events = 0;
  std::array<pulse_counting::ChannelResult, 2> channels;
  double ratio = 0.0;
};
} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "Usage: ./bin/CalRatio_Meas YYYYMMDD\n");
    return 1;
  }
  gROOT->SetBatch(kTRUE);
  try {
    const std::string date = argv[1];
    if (date.size() != 8 ||
        date.find_first_not_of("0123456789") != std::string::npos) {
      throw std::runtime_error("Expected a date in YYYYMMDD format");
    }
    const std::string name = "Meas_" + date;
    const auto input = std::filesystem::path("data_in") / name;
    if (!std::filesystem::is_directory(input)) {
      throw std::runtime_error("Missing input directory: " + input.string());
    }
    struct Group {
      int phi;
      int pmt;
      std::filesystem::path directory;
      std::filesystem::path figures;
    };
    const auto outputDirectory = std::filesystem::path("data_out") / name;
    std::vector<Group> groups;

    // Each configured angle contains ten PMT groups.
    for (int phi : parameters::kPhiAngles) {
      char phiName[4];
      std::snprintf(phiName, sizeof(phiName), "%03d", phi);
      const auto directory = input / phiName;
      const auto figures = outputDirectory / "figures" / phiName;
      for (int pmt = 1; pmt <= 10; ++pmt) {
        // Validate the entire batch before processing or replacing results.
        for (int channel = 0; channel <= 2; ++channel) {
          char filename[32];
          std::snprintf(filename, sizeof(filename), "PMT%02d_ch%d.root", pmt,
                        channel);
          if (!std::filesystem::is_regular_file(directory / filename)) {
            throw std::runtime_error("Missing input: " +
                                     (directory / filename).string());
          }
        }
        groups.push_back({phi, pmt, directory, figures});
      }
    }

    std::vector<pulse_counting::GroupInput> inputs;
    for (const auto &group : groups) {
      inputs.push_back({group.pmt, group.directory, group.figures});
    }
    const auto groupCounts = pulse_counting::countGroups(inputs);
    std::vector<RatioRow> results;
    for (std::size_t index = 0; index < groups.size(); ++index) {
      const auto &group = groups[index];
      const auto &counts = groupCounts[index];
      RatioRow result;
      result.phi = group.phi;
      result.pmt = group.pmt;
      result.events = counts.events;
      result.channels = counts.channels;
      if (result.channels[1].count <= 0) {
        throw std::runtime_error(
            "Nonpositive background-subtracted ch2 count in " +
                                 group.directory.string() + "/PMT" +
                                 std::to_string(group.pmt));
      }
      // The common acquisition count cancels in the channel ratio.
      result.ratio =
          double(result.channels[0].count) / result.channels[1].count;
      std::printf("Phi=%03d PMT%02d: ch1=%.3f ch2=%.3f ratio=%.8f\n",
                  result.phi, result.pmt, result.channels[0].count,
                  result.channels[1].count, result.ratio);
      results.push_back(result);
    }

    // Store one combined row per PMT group.
    const auto outputPath = outputDirectory / "CalRatio.root";
    TFile output(outputPath.c_str(), "RECREATE");
    if (output.IsZombie()) {
      throw std::runtime_error("Cannot create " + outputPath.string());
    }
    TTree tree("Measurement",
               "Background-subtracted pulse-count ratio: ch1 / ch2");
    RatioRow row;
    tree.Branch("Phi", &row.phi, "Phi/I");
    tree.Branch("PMT", &row.pmt, "PMT/I");
    tree.Branch("Events", &row.events, "Events/L");
    tree.Branch("CountCh1", &row.channels[0].count, "CountCh1/D");
    tree.Branch("CountCh2", &row.channels[1].count, "CountCh2/D");
    tree.Branch("MeanCh1", &row.channels[0].mean, "MeanCh1/D");
    tree.Branch("MeanCh2", &row.channels[1].mean, "MeanCh2/D");
    tree.Branch("SigmaCh1", &row.channels[0].sigma, "SigmaCh1/D");
    tree.Branch("SigmaCh2", &row.channels[1].sigma, "SigmaCh2/D");
    tree.Branch("RawCountCh1", &row.channels[0].rawCount,
                "RawCountCh1/L");
    tree.Branch("SidebandCountCh1", &row.channels[0].sidebandCount,
                "SidebandCountCh1/L");
    tree.Branch("BackgroundCh1", &row.channels[0].background,
                "BackgroundCh1/D");
    tree.Branch("BackgroundDensityCh1", &row.channels[0].backgroundDensity,
                "BackgroundDensityCh1/D");
    tree.Branch("RawCountCh2", &row.channels[1].rawCount,
                "RawCountCh2/L");
    tree.Branch("SidebandCountCh2", &row.channels[1].sidebandCount,
                "SidebandCountCh2/L");
    tree.Branch("BackgroundCh2", &row.channels[1].background,
                "BackgroundCh2/D");
    tree.Branch("BackgroundDensityCh2", &row.channels[1].backgroundDensity,
                "BackgroundDensityCh2/D");
    tree.Branch("SignalLowCh1", &row.channels[0].signalLow,
                "SignalLowCh1/I");
    tree.Branch("SignalHighCh1", &row.channels[0].signalHigh,
                "SignalHighCh1/I");
    tree.Branch("BackgroundLowCh1", &row.channels[0].backgroundLow,
                "BackgroundLowCh1/I");
    tree.Branch("BackgroundHighCh1", &row.channels[0].backgroundHigh,
                "BackgroundHighCh1/I");
    tree.Branch("SignalLowCh2", &row.channels[1].signalLow,
                "SignalLowCh2/I");
    tree.Branch("SignalHighCh2", &row.channels[1].signalHigh,
                "SignalHighCh2/I");
    tree.Branch("BackgroundLowCh2", &row.channels[1].backgroundLow,
                "BackgroundLowCh2/I");
    tree.Branch("BackgroundHighCh2", &row.channels[1].backgroundHigh,
                "BackgroundHighCh2/I");
    tree.Branch("RelativeRatio", &row.ratio, "RelativeRatio/D");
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
    csv << "Phi,";
    csv << "PMT,Events,CountCh1,CountCh2,MeanCh1,MeanCh2,SigmaCh1,SigmaCh2,"
           "RelativeRatio,RawCountCh1,RawCountCh2,"
           "SidebandCountCh1,SidebandCountCh2,"
           "BackgroundCh1,BackgroundCh2,BackgroundDensityCh1,"
           "BackgroundDensityCh2,SignalLowCh1,SignalHighCh1,BackgroundLowCh1,"
           "BackgroundHighCh1,SignalLowCh2,SignalHighCh2,BackgroundLowCh2,"
           "BackgroundHighCh2\n";
    csv.precision(17);
    for (const auto &result : results) {
      csv << result.phi << ',';
      csv << result.pmt << ',' << result.events << ','
          << result.channels[0].count << ',' << result.channels[1].count << ','
          << result.channels[0].mean << ',' << result.channels[1].mean << ','
          << result.channels[0].sigma << ',' << result.channels[1].sigma << ','
          << result.ratio << ','
          << result.channels[0].rawCount << ','
          << result.channels[1].rawCount << ','
          << result.channels[0].sidebandCount << ','
          << result.channels[1].sidebandCount << ','
          << result.channels[0].background << ','
          << result.channels[1].background << ','
          << result.channels[0].backgroundDensity << ','
          << result.channels[1].backgroundDensity << ','
          << result.channels[0].signalLow << ','
          << result.channels[0].signalHigh << ','
          << result.channels[0].backgroundLow << ','
          << result.channels[0].backgroundHigh << ','
          << result.channels[1].signalLow << ','
          << result.channels[1].signalHigh << ','
          << result.channels[1].backgroundLow << ','
          << result.channels[1].backgroundHigh << '\n';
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
