# PMT analysis

Analyze synchronized ch0/ch1/ch2 ROOT waveforms and calculate
background-subtracted ch1/ch2 pulse-count ratios.

## Build

Requires ROOT 6 (`root-config` on `PATH`), a C++17 compiler, and GNU Make.
Run all commands from the project root with your existing ROOT environment:

```bash
make -j8
```

## Input layout

Each ROOT file must contain an `Event` TTree with a `Waveform` branch of
`std::vector<int>`. The three channels must have matching event counts and order.

```text
data_in/
  Cali_20261111/
    PMT01_ch0.root
    PMT01_ch1.root
    PMT01_ch2.root
    ...                     # PMT01 through PMT10
  Meas_20261111/
    000/
      PMT01_ch0.root
      PMT01_ch1.root
      PMT01_ch2.root
      ...                   # PMT01 through PMT10
    045/
    ...                     # 090, 135, 180, 225, 270, 315
```

## Run

PreAnalysis processes a complete dataset with ten threads:

```bash
./bin/PreAnalysis Cali Cali_20261115
./bin/PDEAnalysis Cali Cali_20261115

./bin/PreAnalysis Meas Meas_20261111
./bin/PDEAnalysis Meas Meas_20261111
```

`Cali` reads ten PMT01–PMT10 groups from `data_in/<dataset>/` and writes 20
channel files. `Meas` reads ten groups at each angle in `kPhiAngles` (eight by
default) and writes 160 channel files for 80 groups. Each thread handles one
PMT across the configured phi angles. Identical raw groups reuse intermediate
files through relative symlinks; every logical group still gets both outputs.

Set `kPhiReady` in `include/Parameters.h` to select ready measurement angles.
Its boolean flags match `kPhiAngles` by index. `false` skips all ten PMTs at that
angle in PreAnalysis, PDEAnalysis Meas and DrawPDE, even if old intermediate files
exist; missing raw/intermediate files for skipped angles are not required.
Rebuild with `make` after editing. All flags default to `true`.
The combined measurement tree has ten entries per ready angle; with no ready
angles it is empty. Calibration processing is unaffected.

`PDEAnalysis Cali|Meas <dataset>` reads `data_out/<dataset>/PreAnalysis/`
and writes ratio results and timing plots to `data_out/<dataset>/PDE/`.
Run all commands from the project root.

PreAnalysis output is flat, with no phi subdirectories:

- Calibration: `PreAnalysis/Theta090_ch1.root`, `Theta090_ch2.root`, etc.
- Measurement: `PreAnalysis/Phi000_Theta090_ch1.root`,
  `Phi045_Theta090_ch1.root`, etc.

`Theta = 100 - 10 * PMT` in degrees. Calibration files omit Phi because the
calibration has no phi coordinate. Each `Event` tree retains **all acquisition
events**, including rejected pulses, with these branches:

- `Baseline`, `Tp` (global pulse minimum sample), `Vp` (pulse amplitude).
- `Tt` (ch0 trigger sample), `Tr` (fractional pulse timing sample).
- `ValidTrigger` (valid ch0 trigger) and `ValidPulse` (both amplitude cuts
  and a valid timing crossing).

Invalid times are `-1`. Ratios use `Tr - Tt` only when `ValidPulse` is true;
the total event count still includes every entry. Search-window limits and the
main extraction thresholds are stored as metadata in each intermediate file.

The second step reads only `PreAnalysis/`, so it can run without `data_in/`.
Fit, counting-window and plot settings can be changed without reading the raw
waveforms again. Changes to extraction thresholds, baseline settings, waveform
layout, timing fraction or search windows require rerunning PreAnalysis.

PDE results go to `data_out/Cali_<date>/PDE/` or `data_out/Meas_<date>/PDE/`:

- `PDE.root`: `Calibration` (10 rows) or `Measurement` (80 rows with the
  default eight phi angles) TTree. Stored values are `Events`, `CountCh1`,
  `CountCh2`, and `RelativePDE`, plus `Theta` (degrees) and measurement `Phi` identifiers.
  `CountCh1` and `CountCh2` are background-subtracted counts.
- `CalRatio.csv`: the same numerical results.
- `Theta090_ch1.pdf` and `Theta090_ch2.pdf`: calibration timing plots directly
  in `PDE/` by default; measurement names include Phi, e.g. `Phi000_Theta090_ch1.pdf`.
  Measurement plots are also directly in `PDE/`, with no phi subdirectories.
  Labels use `Theta090_ch1` or `Phi000_Theta090_ch1` instead of the PMT number.

The signal window is the fitted mean +/-5 sigma. The two background sidebands
span 5 to 8 sigma. Limits round outward to integer ns edges; lower edges are
included and upper edges excluded. The sideband count is scaled by the actual
window widths before subtraction. Trigger ratio is net count / total laser
events. The reported channel ratio is net ch1 count / net ch2 count; measurement
analysis does not apply fiber-calibration corrections.

PreAnalysis runs ten worker threads, one per PMT. The ratio step reads intermediate files with ten
workers; ROOT fits and plots run on the main thread.

## Parameters and source

Edit `include/Parameters.h`, then rebuild with `make`. It contains thresholds,
channel search windows, fit/sigma settings, the integer `kPhiAngles` array, and
plot settings. The current acquisition uses 1 ns per sample.
Set `kPlotFormat` to `"pdf"` or `"png"` and rebuild to select the timing-plot format.

`PDEAnalysis.cc` combines calibration or measurement groups and writes results;
`PreAnalysis.cc` processes a dataset in ten threads and stores waveform values. `src/PulseCounting.cc` reads intermediate files and provides shared
counting, fitting and plotting. Its `PulseCounter::analyze(ch1, ch2, figures, label)`
returns the counts, event total and relative PDE for one pair; PDEAnalysis
iterates over pairs and combines these results. `PreAnalysis.cc` replaces the previous
`Analysis.cc` executable.

Build artifacts, input/output data, and temporary files are ignored by Git.
Tracked `.gitkeep` files preserve the project directories in a fresh checkout.

## Relative PDE map

Build and run from the project root. Pass the measurement dataset first,
then the calibration dataset. Create the output directory before running:

```bash
make -j8
mkdir -p data_out/figures
./bin/DrawPDE Meas_20261111 Cali_20261115
```

`DrawPDE.cc` applies `R = measurement RelativePDE / calibration RelativePDE`
for each matching theta angle, then plots `100 * (R / mean(R) - 1)` in percent. The mean
weights every ready measurement point equally, including the phi samples at
the pole. Input ratios already use background-subtracted counts.

The output stores `Theta = 100 - 10 * PMT` degrees; the circular map uses radius
`Theta / 90`:
PMT01 is at 90 degrees, PMT09 at 10 degrees, and PMT10 at 0 degrees.
Theta labels sit in the middle of each band. Phi starts at the right and increases
counterclockwise. Colored sectors represent sampled positions without
interpolation; gray marks missing measurements. Sector boundaries follow all
configured phi angles, so disabled angles leave empty sectors. The plot uses `jinpingStyle`.

The program saves a circular map and a second plot with one deviation curve
per phi angle versus theta (0–90 degrees). Both use the same global mean normalization
and the fractional deviation limits set near the top of `DrawPDE.cc`.
Files are saved in `data_out/figures/` as `g2PDE.pdf`
and `g1PDE.pdf`. The extension follows `kPlotFormat`
in `include/Parameters.h`. The program does not create the output directory.
The example measurement is duplicated test data; its map demonstrates the plotting procedure.

## TTS analysis (ch1 only)

```bash
./bin/TTSAnalysis Meas_20261111
mkdir -p data_out/figures
./bin/DrawTTS Meas_20261111
```

TTSAnalysis reads only `PreAnalysis/Phixxx_Thetaxxx_ch1.root`. It needs neither
ch2 files nor a calibration dataset. Only `ValidPulse` entries enter the
`Tr - Tt + 0.5` histogram. The original ten-parameter fit combines the main
Gaussian (channel mode), an earlier Gaussian (high kinetic energy mode), a
constant dark background, and an exponential late tail with its own offset
(surface mode). The tail starts at `mu1 + 3 * sigma1`.
The 185–215 ns range, one-ns bins, shape bounds and eight initial seeds are
configured in `Parameters.h`. With `kTTSAutoInitialize`, each histogram supplies
the peak position, estimated signal area and background level used to shift
seeds and scale normalization bounds. This avoids the old absolute limits
pinning real-data fits at 195 ns or 500 background counts. Disable that option
to use the original absolute limits and seeds.
Each seed resets the minimizer steps. If a vanishing exponential amplitude
makes its decay time unidentifiable, a failed fit is retried with that zero
contribution fixed; NDF reflects the actual number of free parameters.
The converged seed with the smallest full-window chi-square is selected. TTS is the main Gaussian FWHM,
`2 * sqrt(2 * ln(2)) * sigma1`, in ns.
Its reported fit uncertainty is the sigma uncertainty scaled by the same factor.
No calibration subtraction or mean normalization is applied.
Individual fit plots use a logarithmic y-axis with the smallest nonzero bin at
10% of the panel height and the largest at 80%; set `kTTSPlotMinFraction` and
`kTTSPlotMaxFraction` in `Parameters.h` to adjust these positions.

`data_out/<dataset>/TTS/` contains `TTS.root`, `TTS.csv`, and a component fit
plot per ready ch1 group. The model and plotting live in `src/TTSFitting.cc`. The ROOT `Measurement` tree stores `Phi`, `Theta`, `Events`,
`TTS`, `TTSError`, `Chi2`, and `NDF`. Events includes all acquisition entries.
Fits above `kTTSChi2Warning` in chi-square per NDF are reported for inspection,
and retained in the output; numerical convergence does not guarantee that the
model describes an irregular background.
Inputs are read with ten workers; ROOT fitting and plotting run on the main thread.

DrawTTS saves `g2TTS` (circular map) and `g1TTS` (phi lines and markers versus theta, with fit error bars)
in `data_out/figures/`, using `kPlotFormat`. Set the absolute ns plot limits near
the top of `DrawTTS.cc`. Both programs respect `kPhiReady`; disabled angles
remain empty gray sectors with fixed boundaries. DrawTTS requires the figures
directory to exist. Shared PDE/TTS map drawing lives in `src/AngularPlot.cc`.
