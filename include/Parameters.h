#pragma once

#include <array>
#include <string_view>

// Edit these values and run make to apply them to the analysis and plotting programs.
// Timing windows are [low, high) sample offsets from the ch0 trigger.
// The current acquisition has one sample per ns.
namespace parameters {
struct TimeWindow {
  int low;
  int high;
};

// Waveform layout and amplitude cuts (ADC counts).
inline constexpr int kWaveformSamples = 1029;
inline constexpr double kBaselineThreshold = 3.0;
inline constexpr double kPulseThreshold = 5.0;
inline constexpr double kTriggerThreshold = 10.0;
inline constexpr double kTimingFraction = 0.10;

// Baseline regions relative to the test-channel pulse minimum.
inline constexpr TimeWindow kBaselineBefore{-200, -10};
inline constexpr TimeWindow kBaselineAfter{100, 200};
inline constexpr int kBaselineExclusionRadius = 10;
inline constexpr int kTriggerBaselineSamples = 150;

// Test-channel search windows, including the extra space for sidebands.
// Array order: ch1, ch2. Rerun PreAnalysis after changing these windows.
inline constexpr std::array<TimeWindow, 2> kChannelWindows{{
    {180, 230},
    {100, 150},
}};

// Measurement positions in degrees. Directory names are padded to three digits.
// Add, remove, or reorder angles here; the measurement loop follows this array.
inline constexpr std::array kPhiAngles{0, 45, 90, 135, 180, 225, 270, 315};
// Same index as kPhiAngles: false skips all ten PMTs at that angle.
inline constexpr std::array kPhiReady{true, true, true, true, true, true, true, true};
static_assert(kPhiReady.size() == kPhiAngles.size(),
              "kPhiReady must have one flag for each kPhiAngles entry");

// Gaussian fit and integer-rounded signal/background windows.
inline constexpr double kFitHalfWidth = 15.0;
inline constexpr double kInitialFitSigma = 1.5; // Start inside the allowed range.
inline constexpr double kFitMeanHalfWidth = 5.0; // Relative to peak-bin center (ns).
inline constexpr double kFitSigmaMin = 0.0, kFitSigmaMax = 3.0; // ns
inline constexpr double kFitAmplitudeMinFactor = 0.1;
inline constexpr double kFitAmplitudeMaxFactor = 5.0;
inline constexpr double kSignalSigma = 5.0;
inline constexpr double kBackgroundSigma = 8.0;
inline constexpr int kDelayHistogramBins = 350;
inline constexpr int kDelayHistogramLow = -50;
inline constexpr int kDelayHistogramHigh = 300;

// Legacy ch1 TTS model: main/early Gaussians, dark noise and a late tail.
// Gaussian amplitudes are areas, as defined by Gaus() in Function.cc.
inline constexpr TimeWindow kTTSFitWindow{185, 215};
inline constexpr double kTTSTailStartSigma = 3.0;
// Adapt the legacy seeds and normalization limits to each measured histogram.
inline constexpr bool kTTSAutoInitialize = true;
inline constexpr double kTTSMeanHalfWidth = 3.0; // ns around the highest bin.
inline constexpr double kTTSMainAreaMinFactor = 0.05, kTTSMainAreaMaxFactor = 3.0;
inline constexpr double kTTSEarlyAreaMaxFactor = 2.0;
inline constexpr double kTTSBackgroundMaxFactor = 5.0;
inline constexpr double kTTSTailMaxPeakFactor = 1.0;
inline constexpr double kTTSChi2Warning = 10.0; // Report poor model agreement; do not hide rows.
// Heights of the smallest nonzero and largest bins on the logarithmic y-axis.
inline constexpr double kTTSPlotMinFraction = 0.10;
inline constexpr double kTTSPlotMaxFraction = 0.80;
static_assert(0 <= kTTSPlotMinFraction &&
              kTTSPlotMinFraction < kTTSPlotMaxFraction && kTTSPlotMaxFraction <= 1);
// Order: A1, mu1, sigma1, A2, dmu12, sigma2, B4, A3, tau, B3.
inline constexpr std::array<std::array<double, 2>, 10> kTTSParameterBounds{{
    {5.0e4, 2.0e5}, {195, 203}, {0.3, 3.0}, {1.0e-6, 4.0e4},
    {0.05, 5.0}, {0.4, 6.0}, {1.0, 500.0}, {0.0, 5.0e4},
    {0.2, 50.0}, {0.0, 500.0},
}};
inline constexpr std::array<std::array<double, 10>, 8> kTTSFitSeeds{{
    {8.5e4, 199.5, 0.8, 8.0e3, 2.5, 2.0, 3.0, 500.0, 8.0, 3.0},
    {8.5e4, 199.5, 0.8, 8.0e3, 1.5, 2.0, 3.0, 800.0, 6.0, 3.0},
    {8.5e4, 200.0, 0.7, 8.0e3, 2.0, 1.5, 5.0, 500.0, 8.0, 5.0},
    {8.5e4, 200.0, 0.7, 1.0e4, 2.0, 1.5, 5.0, 1.0e3, 5.0, 5.0},
    {8.5e4, 200.0, 0.7, 8.0e3, 3.0, 1.0, 5.0, 300.0, 10.0, 5.0},
    {8.5e4, 200.0, 0.7, 1.5e4, 1.5, 2.0, 5.0, 1.0e3, 8.0, 5.0},
    {8.5e4, 200.0, 0.7, 3.0e3, 0.5, 2.5, 8.0, 300.0, 12.0, 8.0},
    {8.5e4, 199.5, 0.8, 2.0e4, 1.5, 1.5, 7.0, 1.5e3, 6.0, 7.0},
}};
static_assert(kTTSFitWindow.high - kTTSFitWindow.low > 10);
static_assert(kTTSMeanHalfWidth > 0 && kTTSMainAreaMinFactor > 0 &&
              kTTSMainAreaMaxFactor > kTTSMainAreaMinFactor &&
              kTTSEarlyAreaMaxFactor > 0 && kTTSBackgroundMaxFactor > 0 &&
              kTTSTailMaxPeakFactor > 0 && kTTSChi2Warning > 0);

// Diagnostic plot ranges (ns) and fractions of the y-axis range.
inline constexpr std::string_view kPlotFormat = "pdf"; // "pdf" or "png"
inline constexpr double kPlotTimePadding = 5.0;
inline constexpr double kPlotPeakFraction = 0.80;
inline constexpr double kWindowMarkerFraction = 0.20;
inline constexpr int kGaussianPlotPoints = 2000;
inline constexpr double kGroupLabelX = 0.70;
inline constexpr double kGroupLabelY = 0.40;
inline constexpr double kGroupLabelTextSize = 0.048;

static_assert(kTriggerBaselineSamples > 0 &&
              kTriggerBaselineSamples <= kWaveformSamples);
static_assert(kBaselineBefore.low < kBaselineBefore.high &&
              kBaselineBefore.high <= 0 && kBaselineAfter.low >= 0 &&
              kBaselineAfter.low < kBaselineAfter.high);
static_assert(kBaselineExclusionRadius >= 0);
static_assert(kTimingFraction > 0.0 && kTimingFraction < 1.0);
static_assert(kChannelWindows[0].low < kChannelWindows[0].high &&
              kChannelWindows[1].low < kChannelWindows[1].high);
static_assert(kSignalSigma > 0.0 && kBackgroundSigma > kSignalSigma);
static_assert(kFitHalfWidth > 0.0 && kInitialFitSigma > 0.0);
static_assert(kFitMeanHalfWidth > 0.0 && kFitSigmaMin >= 0.0 &&
              kFitSigmaMax > kFitSigmaMin &&
              kInitialFitSigma >= kFitSigmaMin && kInitialFitSigma <= kFitSigmaMax);
static_assert(kFitAmplitudeMinFactor > 0.0 &&
              kFitAmplitudeMaxFactor > kFitAmplitudeMinFactor);
static_assert(kDelayHistogramBins ==
              kDelayHistogramHigh - kDelayHistogramLow,
              "Delay histogram bins must have integer, one-ns edges");
static_assert(kPlotTimePadding >= 0.0 && kPlotPeakFraction > 0.0 &&
              kPlotPeakFraction <= 1.0 && kWindowMarkerFraction > 0.0 &&
              kWindowMarkerFraction <= 1.0);
static_assert(kGaussianPlotPoints >= 2);
static_assert(kPlotFormat == "pdf" || kPlotFormat == "png",
              "Plot format must be pdf or png");
static_assert(kGroupLabelX >= 0.0 && kGroupLabelX <= 1.0 &&
              kGroupLabelY >= 0.0 && kGroupLabelY <= 1.0 &&
              kGroupLabelTextSize > 0.0);
constexpr bool validPhiAngles() {
  if (kPhiAngles.empty()) {
    return false;
  }
  for (unsigned i = 0; i < kPhiAngles.size(); ++i) {
    if (kPhiAngles[i] < 0 || kPhiAngles[i] >= 360) {
      return false;
    }
    for (unsigned j = 0; j < i; ++j) {
      if (kPhiAngles[i] == kPhiAngles[j]) {
        return false;
      }
    }
  }
  return true;
}
static_assert(validPhiAngles(),
              "Phi angles must be unique and within [0, 360)");
} // namespace parameters
