#include <cmath>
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

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "Usage: ./bin/TTSAnalysis <Meas_dataset>\n");
    return 1;
  }
  gROOT->SetBatch(kTRUE);
  try {
    const std::filesystem::path dataset = argv[1];
    if (dataset.empty() || dataset != dataset.filename() || dataset == "." || dataset == "..")
      throw std::runtime_error("Provide a measurement dataset name, e.g. Meas_20261123");
    const auto directory = std::filesystem::path("data_out") / dataset;
    const auto outputDirectory = directory / "TTS";
    struct Group { int phi, theta; std::string label; std::filesystem::path file; };
    std::vector<Group> groups;
    std::vector<std::filesystem::path> inputs;
    for (std::size_t i = 0; i < parameters::kPhiAngles.size(); ++i) {
      const int phi = parameters::kPhiAngles[i];
      if (!parameters::kPhiReady[i]) {
        std::printf("Skipping Phi%03d: not ready\n", phi);
        continue;
      }
      for (int pmt = 1; pmt <= 10; ++pmt) {
        const int theta = 100 - 10 * pmt;
        char label[32];
        std::snprintf(label, sizeof(label), "Phi%03d_Theta%03d", phi, theta);
        auto file = directory / "PreAnalysis" / (std::string(label) + "_ch1.root");
        groups.push_back({phi, theta, label, file});
        inputs.push_back(file);
      }
    }
    pulse_counting::TimingAnalyzer analyzer(inputs);
    struct Row {
      int phi = 0, theta = 0;
      Long64_t events = 0;
      double tts = 0, error = 0, chi2 = 0;
      int ndf = 0;
    };
    std::vector<Row> rows;
    const double fwhmFactor = 2 * std::sqrt(2 * std::log(2.));
    for (const auto &group : groups) {
      const auto result = analyzer.analyze(group.file, outputDirectory, group.label);
      const double tts = fwhmFactor * result.channel.sigma;
      const double error = fwhmFactor * result.channel.sigmaError;
      if (!std::isfinite(error) || error < 0)
        throw std::runtime_error("Invalid Gaussian width uncertainty for " + group.label);
      rows.push_back({group.phi, group.theta, result.events, tts, error,
                      result.channel.chi2, result.channel.ndf});
      std::printf("%s_ch1: TTS (FWHM) = %.6f +/- %.6f ns\n", group.label.c_str(), tts, error);
    }
    std::filesystem::create_directories(outputDirectory);
    TFile output((outputDirectory / "TTS.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("Cannot create TTS.root");
    TTree tree("Measurement", "ch1 Gaussian FWHM in ns; no calibration subtraction");
    Row row;
    tree.Branch("Phi", &row.phi, "Phi/I");
    tree.Branch("Theta", &row.theta, "Theta/I");
    tree.Branch("Events", &row.events, "Events/L");
    tree.Branch("TTS", &row.tts, "TTS/D");
    tree.Branch("TTSError", &row.error, "TTSError/D");
    tree.Branch("Chi2", &row.chi2, "Chi2/D");
    tree.Branch("NDF", &row.ndf, "NDF/I");
    for (const auto &value : rows) {
      row = value;
      if (tree.Fill() < 0) throw std::runtime_error("Cannot fill TTS tree");
    }
    if (tree.Write() <= 0) throw std::runtime_error("Cannot write TTS tree");
    std::ofstream csv(outputDirectory / "TTS.csv");
    csv << "Phi,Theta,Events,TTS,TTSError,Chi2,NDF\n";
    csv.precision(17);
    for (const auto &value : rows)
      csv << value.phi << ',' << value.theta << ',' << value.events << ','
          << value.tts << ',' << value.error << ',' << value.chi2 << ',' << value.ndf << '\n';
    if (!csv) throw std::runtime_error("Cannot write TTS.csv");
    std::size_t poorFits = 0;
    for (const auto &value : rows)
      if (value.chi2 / value.ndf > parameters::kTTSChi2Warning) ++poorFits;
    std::printf("Saved %zu ch1 groups in %s (%zu with chi2/NDF > %.1f)\n",
                rows.size(), outputDirectory.c_str(), poorFits, parameters::kTTSChi2Warning);
  } catch (const std::exception &error) {
    std::fprintf(stderr, "TTS analysis failed: %s\n", error.what());
    return 1;
  }
  return 0;
}
