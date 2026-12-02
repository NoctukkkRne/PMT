#include "Parameters.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <exception>
#include <fstream>
#include <future>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "TDirectory.h"
#include "TFile.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TTree.h"

namespace cfg = parameters;
namespace {
using Files = std::array<std::filesystem::path, 3>;

struct Input {
  std::unique_ptr<TFile> file;
  TTree *tree = nullptr;
  std::vector<int> *waveform = nullptr;
  explicit Input(const std::filesystem::path &path)
      : file(TFile::Open(path.c_str(), "READ")) {
    if (!file || file->IsZombie()) throw std::runtime_error("Cannot open " + path.string());
    file->GetObject("Event", tree);
    if (!tree || tree->SetBranchAddress("Waveform", &waveform) < 0)
      throw std::runtime_error("Missing Event/Waveform in " + path.string());
  }
  ~Input() {
    if (tree) tree->ResetBranchAddresses();
    delete waveform;
  }
  void read(Long64_t entry) {
    if (tree->GetEntry(entry) <= 0 || !waveform || waveform->size() != cfg::kWaveformSamples)
      throw std::runtime_error("Invalid waveform at entry " + std::to_string(entry));
  }
};

struct Pulse {
  double baseline = std::nan(""), vp = 0;
  int tt = -1, tr = -1, tp = -1;
  bool trigger = false, trigger1 = false, trigger2 = false, valid = false;
};

Pulse analyze(const std::vector<int> &waveform, int tt, cfg::TimeWindow window) {
  Pulse pulse;
  pulse.tt = tt;
  pulse.trigger = tt >= 0;
  pulse.tp = std::min_element(waveform.begin(), waveform.end()) - waveform.begin();
  std::array<bool, cfg::kWaveformSamples> selected{};
  for (int i = std::max(pulse.tp + cfg::kBaselineBefore.low, 0);
       i < std::max(pulse.tp + cfg::kBaselineBefore.high, 0); ++i) selected[i] = true;
  for (int i = std::min(pulse.tp + cfg::kBaselineAfter.low, cfg::kWaveformSamples);
       i < std::min(pulse.tp + cfg::kBaselineAfter.high, cfg::kWaveformSamples); ++i)
    selected[i] = true;
  const auto baseline = [&] {
    double sum = 0;
    int count = 0;
    for (int i = 0; i < cfg::kWaveformSamples; ++i) {
      if (selected[i]) { sum += waveform[i]; ++count; }
    }
    return count ? sum / count : std::nan("");
  };
  const double initial = baseline();
  for (int i = 0; i < cfg::kWaveformSamples; ++i) {
    if (initial - waveform[i] > cfg::kBaselineThreshold) {
      for (int j = std::max(i - cfg::kBaselineExclusionRadius, 0);
           j <= std::min(i + cfg::kBaselineExclusionRadius, cfg::kWaveformSamples - 1); ++j)
        selected[j] = false;
    }
  }
  pulse.baseline = baseline();
  if (!std::isfinite(pulse.baseline)) return pulse;
  pulse.vp = pulse.baseline - waveform[pulse.tp];
  pulse.trigger1 = pulse.vp >= cfg::kPulseThreshold;
  if (!pulse.trigger || !pulse.trigger1) return pulse;
  const int begin = tt + window.low, end = tt + window.high;
  if (begin < 0 || end > cfg::kWaveformSamples || begin >= end) return pulse;
  const int minimum = std::min_element(waveform.begin() + begin, waveform.begin() + end) - waveform.begin();
  pulse.vp = pulse.baseline - waveform[minimum];
  pulse.trigger2 = pulse.vp >= cfg::kPulseThreshold;
  if (!pulse.trigger2) return pulse;
  for (int i = minimum; i >= begin; --i) {
    if (pulse.baseline - waveform[i] < cfg::kTimingFraction * pulse.vp) {
      pulse.tr = i;
      pulse.valid = true;
      break;
    }
  }
  return pulse;
}

void writeGroup(const std::filesystem::path &outputPrefix, const Files &files) {
  TDirectory::TContext context(nullptr);
  Input trigger(files[0]), ch1(files[1]), ch2(files[2]);
  const Long64_t events = trigger.tree->GetEntries();
  if (events <= 0 || ch1.tree->GetEntries() != events || ch2.tree->GetEntries() != events)
    throw std::runtime_error("Empty or mismatched input events: " + files[0].string());
  if (outputPrefix.has_parent_path())
    std::filesystem::create_directories(outputPrefix.parent_path());
  std::array<std::filesystem::path, 2> paths, temporary;
  std::array<std::unique_ptr<TFile>, 2> output;
  std::array<std::unique_ptr<TTree>, 2> trees;
  std::array<Pulse, 2> pulses;
  try {
    for (int ch = 0; ch < 2; ++ch) {
      paths[ch] = outputPrefix.string() + "_ch" + std::to_string(ch + 1) + ".root";
      for (const auto &input : files) {
        if (std::filesystem::exists(paths[ch]) && std::filesystem::equivalent(paths[ch], input))
          throw std::runtime_error("Output would overwrite a raw input: " + paths[ch].string());
      }
      temporary[ch] = paths[ch].string() + ".tmp";
      output[ch].reset(TFile::Open(temporary[ch].c_str(), "RECREATE"));
      if (!output[ch] || output[ch]->IsZombie()) throw std::runtime_error("Cannot create PreAnalysis output");
      trees[ch] = std::make_unique<TTree>("Event", "Waveform quantities; one entry per acquisition event");
      trees[ch]->SetDirectory(output[ch].get());
      auto &p = pulses[ch];
      trees[ch]->Branch("Baseline", &p.baseline, "Baseline/D");
      trees[ch]->Branch("Vp", &p.vp, "Vp/D");
      trees[ch]->Branch("Tp", &p.tp, "Tp/I");
      trees[ch]->Branch("Tt", &p.tt, "Tt/I");
      trees[ch]->Branch("Tr", &p.tr, "Tr/I");
      trees[ch]->Branch("ValidTrigger", &p.trigger, "ValidTrigger/O");
      trees[ch]->Branch("Trigger1", &p.trigger1, "Trigger1/O");
      trees[ch]->Branch("Trigger2", &p.trigger2, "Trigger2/O");
      trees[ch]->Branch("ValidPulse", &p.valid, "ValidPulse/O");
    }
    for (Long64_t entry = 0; entry < events; ++entry) {
      trigger.read(entry); ch1.read(entry); ch2.read(entry);
      const auto &waveform = *trigger.waveform;
      const double baseline = std::accumulate(waveform.begin(), waveform.begin() + cfg::kTriggerBaselineSamples, 0.) / cfg::kTriggerBaselineSamples;
      int tt = -1;
      for (int i = 0; i < cfg::kWaveformSamples; ++i) {
        if (waveform[i] > baseline + cfg::kTriggerThreshold) { tt = i; break; }
      }
      pulses[0] = analyze(*ch1.waveform, tt, cfg::kChannelWindows[0]);
      pulses[1] = analyze(*ch2.waveform, tt, cfg::kChannelWindows[1]);
      for (auto &tree : trees)
        if (tree->Fill() < 0) throw std::runtime_error("Cannot fill PreAnalysis event");
    }
    for (int ch = 0; ch < 2; ++ch) {
      output[ch]->cd();
      const auto window = cfg::kChannelWindows[ch];
      if (trees[ch]->Write() <= 0 ||
          TParameter<int>("SearchLow", window.low).Write() <= 0 ||
          TParameter<int>("SearchHigh", window.high).Write() <= 0 ||
          TParameter<double>("PulseThreshold", cfg::kPulseThreshold).Write() <= 0 ||
          TParameter<double>("TriggerThreshold", cfg::kTriggerThreshold).Write() <= 0 ||
          TParameter<double>("TimingFraction", cfg::kTimingFraction).Write() <= 0)
        throw std::runtime_error("Cannot write PreAnalysis output");
      trees[ch]->SetDirectory(nullptr);
      trees[ch].reset();
      output[ch]->Close();
    }
    for (int ch = 0; ch < 2; ++ch) std::filesystem::rename(temporary[ch], paths[ch]);
  } catch (...) {
    for (int ch = 0; ch < 2; ++ch) {
      if (trees[ch]) trees[ch]->SetDirectory(nullptr);
      trees[ch].reset(); output[ch].reset();
      std::error_code ignored;
      if (!temporary[ch].empty()) std::filesystem::remove(temporary[ch], ignored);
    }
    throw;
  }
}
struct Job {
  int pmt;
  Files files;
  std::filesystem::path output;
};

// Reuse a group only when all three raw channels are identical.
bool identical(const std::filesystem::path &a, const std::filesystem::path &b) {
  if (std::filesystem::equivalent(a, b)) return true;
  if (std::filesystem::file_size(a) != std::filesystem::file_size(b)) return false;
  std::ifstream left(a, std::ios::binary), right(b, std::ios::binary);
  if (!left || !right) throw std::runtime_error("Cannot compare raw inputs");
  std::vector<char> x(1024 * 1024), y(x.size());
  do {
    left.read(x.data(), x.size()); right.read(y.data(), y.size());
    if (left.bad() || right.bad()) throw std::runtime_error("Error comparing raw inputs");
    if (left.gcount() != right.gcount() ||
        !std::equal(x.begin(), x.begin() + left.gcount(), y.begin())) return false;
  } while (left.gcount());
  return true;
}

void runBatch(const std::vector<Job> &jobs) {
  ROOT::EnableThreadSafety();
  // Validate the whole dataset before creating output files.
  for (const auto &job : jobs) {
    for (const auto &file : job.files) {
      if (!std::filesystem::is_regular_file(file))
        throw std::runtime_error("Missing raw input: " + file.string());
    }
  }
  std::vector<std::size_t> order(jobs.size()), source(jobs.size()), unique;
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) {
    return jobs[a].pmt < jobs[b].pmt;
  });
  for (auto i : order) {
    auto match = std::find_if(unique.begin(), unique.end(), [&](auto other) {
      for (int ch = 0; ch < 3; ++ch)
        if (!identical(jobs[i].files[ch], jobs[other].files[ch])) return false;
      return true;
    });
    if (match == unique.end()) { unique.push_back(i); source[i] = i; }
    else source[i] = *match;
  }

  // Each of the ten threads owns one PMT across all phi angles.
  std::array<std::future<void>, 10> workers;
  for (int worker = 0; worker < 10; ++worker) {
    const auto assigned = std::count_if(jobs.begin(), jobs.end(), [&](const auto &job) {
      return job.pmt == worker + 1;
    });
    const auto count = std::count_if(unique.begin(), unique.end(), [&](auto i) {
      return jobs[i].pmt == worker + 1;
    });
    std::printf("Worker %d: PMT%02d, %zu groups, %zu unique waveform groups\n",
                worker, worker + 1, std::size_t(assigned), std::size_t(count));
    workers[worker] = std::async(std::launch::async, [&, worker] {
      for (auto i : unique)
        if (jobs[i].pmt == worker + 1) writeGroup(jobs[i].output, jobs[i].files);
    });
  }
  std::exception_ptr failure;
  for (auto &worker : workers) {
    try { worker.get(); } catch (...) { if (!failure) failure = std::current_exception(); }
  }
  if (failure) std::rethrow_exception(failure);

  // Identical example acquisitions share results through relative symlinks.
  for (std::size_t i = 0; i < jobs.size(); ++i) {
    if (source[i] == i) continue;
    std::filesystem::create_directories(jobs[i].output.parent_path());
    for (int ch = 1; ch <= 2; ++ch) {
      const auto suffix = "_ch" + std::to_string(ch) + ".root";
      const auto target = std::filesystem::path(jobs[source[i]].output.string() + suffix);
      const auto destination = std::filesystem::path(jobs[i].output.string() + suffix);
      const auto temporary = destination.string() + ".link.tmp";
      std::filesystem::remove(temporary);
      std::filesystem::create_symlink(target.lexically_relative(destination.parent_path()), temporary);
      std::filesystem::rename(temporary, destination);
    }
  }
}
} // namespace

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "Usage: ./bin/PreAnalysis Cali|Meas <dataset>\n");
    return 1;
  }
  try {
    const std::string mode = argv[1];
    const std::filesystem::path dataset = argv[2];
    if (mode != "Cali" && mode != "Meas")
      throw std::runtime_error("Mode must be Cali or Meas");
    if (dataset.empty() || dataset != dataset.filename() || dataset == "." || dataset == "..")
      throw std::runtime_error("Provide a dataset name, e.g. Cali_20261115");
    const auto input = std::filesystem::path("data_in") / dataset;
    const auto output = std::filesystem::path("data_out") / dataset / "PreAnalysis";
    std::vector<Job> jobs;
    const auto addGroups = [&](const std::string &phi) {
      for (int pmt = 1; pmt <= 10; ++pmt) {
        char raw[16], angle[16];
        std::snprintf(raw, sizeof(raw), "PMT%02d", pmt);
        std::snprintf(angle, sizeof(angle), "Theta%03d", 100 - 10 * pmt);
        const auto prefix = (phi.empty() ? input : input / phi) / raw;
        Job job{pmt, {}, output / (phi.empty() ? std::string(angle) : "Phi" + phi + "_" + angle)};
        for (int ch = 0; ch < 3; ++ch)
          job.files[ch] = prefix.string() + "_ch" + std::to_string(ch) + ".root";
        jobs.push_back(std::move(job));
      }
    };
    if (mode == "Cali") addGroups("");
    else {
      for (std::size_t i = 0; i < cfg::kPhiAngles.size(); ++i) {
        const int phi = cfg::kPhiAngles[i];
        if (!cfg::kPhiReady[i]) {
          std::printf("Skipping Phi%03d: not ready\n", phi);
          continue;
        }
        char name[4];
        std::snprintf(name, sizeof(name), "%03d", phi);
        addGroups(name);
      }
    }
    runBatch(jobs);
    std::printf("Saved %zu groups (%zu channel files) in %s using 10 threads\n",
                jobs.size(), 2 * jobs.size(), output.c_str());
  } catch (const std::exception &error) {
    std::fprintf(stderr, "PreAnalysis failed: %s\n", error.what());
    return 1;
  }
  return 0;
}
