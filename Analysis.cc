#include <algorithm>
#include <cstring>
#include <iostream>
#include <numeric>
#include <vector>

#include "Parameters.h"
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"

namespace cfg = parameters;

// Select baseline samples around the pulse, with padding for exclusion windows.
class Ctrler {
public:
  Ctrler() {};
  ~Ctrler() {};

  void reset() { memset(ifcal, false, sizeof(ifcal)); }

  // Use regions before and after the negative pulse to estimate the baseline.
  void set(int id) {
    const int begin1 = std::max(id + cfg::kBaselineBefore.low, 0);
    const int end1 = std::max(id + cfg::kBaselineBefore.high, 0);
    const int begin2 =
        std::min(id + cfg::kBaselineAfter.low, cfg::kWaveformSamples);
    const int end2 =
        std::min(id + cfg::kBaselineAfter.high, cfg::kWaveformSamples);

    memset(ifcal + cfg::kBaselineExclusionRadius + begin1, true, end1 - begin1);
    memset(ifcal + cfg::kBaselineExclusionRadius + begin2, true, end2 - begin2);
  }

  // Exclude the sample and its configured neighborhood.
  void off(int id) {
    memset(ifcal + id, false, 2 * cfg::kBaselineExclusionRadius + 1);
  }

  bool at(int id) const { return ifcal[id + cfg::kBaselineExclusionRadius]; }

private:
  bool ifcal[cfg::kWaveformSamples + 2 * cfg::kBaselineExclusionRadius];
};

int main(int argc, char **argv) {
  if (argc != 4 && argc != 6) {
    printf("Usage: ./bin/Analysis [TrgPath] [TestPath] [OutPath] "
           "[Tmin Tmax]\n");
    exit(0);
  }

  const char *TrgPath = argv[1];
  const char *TestPath = argv[2];
  const char *OutPath = argv[3];
  // Optional command-line windows override Parameters.h defaults.
  const auto window =
      cfg::kChannelWindows[strstr(TestPath, "_ch2") != nullptr ? 1 : 0];
  const int Tmin = argc == 6 ? atoi(argv[4]) : window.low;
  const int Tmax = argc == 6 ? atoi(argv[5]) : window.high;

  // Trigger and test inputs must have matching event order.
  std::vector<int> *Waveform_0 = nullptr;
  TChain *tcEvent_0 = new TChain("Event");
  tcEvent_0->Add(TrgPath);
  tcEvent_0->SetBranchAddress("Waveform", &Waveform_0);

  std::vector<int> *Waveform_1 = nullptr;
  TChain *tcEvent_1 = new TChain("Event");
  tcEvent_1->Add(TestPath);
  tcEvent_1->SetBranchAddress("Waveform", &Waveform_1);

  int tp, tt, tr;
  double vp, baseline;
  bool Trigger1, Trigger2;

  TFile *tfOutput = TFile::Open(OutPath, "recreate");
  TTree *ttEvent = new TTree("Event", "");
  ttEvent->Branch("Baseline", &baseline);
  ttEvent->Branch("Tp", &tp);
  ttEvent->Branch("Vp", &vp);
  ttEvent->Branch("Tt", &tt);
  ttEvent->Branch("Tr", &tr);
  ttEvent->Branch("Trigger1", &Trigger1);
  ttEvent->Branch("Trigger2", &Trigger2);

  Ctrler *fctrl = new Ctrler();
  int count;

  for (long long eid = 0; eid < tcEvent_1->GetEntries(); ++eid) {
    tcEvent_1->GetEntry(eid);
    fctrl->reset();

    // Locate the negative pulse minimum in the full test waveform.
    auto iter = std::min_element(Waveform_1->begin(), Waveform_1->end());
    tp = iter - Waveform_1->begin();
    fctrl->set(tp);

    // Estimate the baseline from the selected regions.
    baseline = 0.0;
    count = 0;
    for (int id = 0; id < cfg::kWaveformSamples; ++id) {
      if (fctrl->at(id)) {
        baseline += Waveform_1->at(id);
        ++count;
      }
    }
    baseline /= count;

    // Reject negative excursions and their neighbors from the baseline regions.
    for (int id = 0; id < cfg::kWaveformSamples; ++id) {
      if (baseline - Waveform_1->at(id) > cfg::kBaselineThreshold) {
        fctrl->off(id);
      }
    }

    // Recalculate the baseline after rejecting pulse-like samples.
    baseline = 0.0;
    count = 0;
    for (int id = 0; id < cfg::kWaveformSamples; ++id) {
      if (fctrl->at(id)) {
        baseline += Waveform_1->at(id);
        ++count;
      }
    }
    baseline /= count;

    // Apply the initial amplitude threshold before timing analysis.
    vp = baseline - *(iter);
    Trigger1 = (vp >= cfg::kPulseThreshold);

    if (Trigger1) {
      // Find the first trigger sample passing the configured threshold.
      tcEvent_0->GetEntry(eid);
      double baseline_1 =
          std::accumulate(Waveform_0->begin(),
                          Waveform_0->begin() + cfg::kTriggerBaselineSamples,
                          0.0) /
          cfg::kTriggerBaselineSamples;
      for (int id = 0; id < cfg::kWaveformSamples; ++id) {
        if (Waveform_0->at(id) > baseline_1 + cfg::kTriggerThreshold) {
          tt = id;
          break;
        }
      }

      // Refine the pulse amplitude within [tt + Tmin, tt + Tmax).
      iter = std::min_element(Waveform_1->begin() + tt + Tmin,
                             Waveform_1->begin() + tt + Tmax);
      vp = baseline - *iter;
      Trigger2 = (vp >= cfg::kPulseThreshold);

      if (Trigger2) {
        // Walk backward to the configured fractional-amplitude crossing.
        for (; iter >= Waveform_1->begin() + tt + Tmin; --iter) {
          if (baseline - *iter < cfg::kTimingFraction * vp) {
            tr = iter - Waveform_1->begin();
            break;
          }
        }
      } else {
        tr = 0;
      }
    } else {
      Trigger2 = false;
      tr = 0;
    }

    ttEvent->Fill();
  }

  tfOutput->cd();
  ttEvent->Write();
  tfOutput->Close();

  return 0;
}
