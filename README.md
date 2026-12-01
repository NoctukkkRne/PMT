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

```bash
bash script/CalRatio_Cali.sh 20261111
bash script/CalRatio_Meas.sh 20261111
```

The scripts create the output directories and run the compiled programs.
You can also invoke them directly:

```bash
./bin/CalRatio_Cali 20261111
./bin/CalRatio_Meas 20261111
```

Results go to `data_out/Cali_<date>/` or `data_out/Meas_<date>/`:

- `CalRatio.root`: `Calibration` (10 rows) or `Measurement` (80 rows with the
  default eight phi angles) TTree, with counts, fit parameters, and ratios.
- `CalRatio.csv`: the same numerical results.
- `figures/`: PDF timing plots; measurement plots have phi subdirectories.

The signal window is the fitted mean +/-5 sigma. The two background sidebands
span 5 to 8 sigma. Limits round outward to integer ns edges; lower edges are
included and upper edges excluded. The sideband count is scaled by the actual
window widths before subtraction. Trigger ratio is net count / total laser
events. The reported channel ratio is net ch1 count / net ch2 count; measurement
analysis does not apply fiber-calibration corrections.

Waveform extraction uses ten workers, one per PMT. Identical inputs share
extracted delays. ROOT fitting and plotting run on the main thread.

## Parameters and source

Edit `include/Parameters.h`, then rebuild with `make`. It contains thresholds,
channel search windows, fit/sigma settings, the integer `kPhiAngles` array, and
plot settings. The current acquisition uses 1 ns per sample.

`CalRatio_Cali.cc` and `CalRatio_Meas.cc` combine groups and write results;
`src/PulseCounting.cc` provides shared waveform processing and plotting.
`Analysis.cc` is the standalone event-analysis program.

Build artifacts, input/output data, and temporary files are ignored by Git.
Tracked `.gitkeep` files preserve the project directories in a fresh checkout.

## Relative PDE map

Set `CaliPath` and `MeasPath` near the top of `macro/DrawPDE.cc`. Paths are
relative to the project root; absolute paths also work. Then run:

```bash
cd macro
root DrawPDE.cc
```

The macro applies `R = measurement RelativeRatio / calibration RelativeRatio`
for each matching PMT, then plots `100 * (R / mean(R) - 1)` in percent. The mean
weights every recorded measurement point equally, including the phi samples at
the pole. Input ratios already use background-subtracted counts.

The circular map uses `theta = 100 - 10 * PMT` degrees and radius `theta / 90`:
PMT01 is at 90 degrees, PMT09 at 10 degrees, and PMT10 at 0 degrees.
Theta labels sit in the middle of each band. Phi starts at the right and increases
counterclockwise. Colored sectors represent sampled positions without
interpolation; gray marks missing measurements. The plot uses `jinpingStyle`.

The macro opens the circular map and a second canvas with one deviation curve
per phi angle across PMT01–PMT10. Both use the same global mean normalization
and the fractional deviation limits set near the top of the macro.
The macro does not save files. The example
measurement is duplicated test data; its map demonstrates the plotting procedure.
