# Astrid

[![Rust Codecov](https://codecov.io/gh/weberdak/astrid/branch/main/graph/badge.svg)](https://codecov.io/gh/weberdak/astrid)

A high-performance tool for simulating PISA wheels and fitting them to oriented
solid-state NMR data from transmembrane α-helical peptides and proteins.

Astrid enables you to:

* **Simulate** PISA wheels with customisable parameters for helical orientation
  and dynamics, lipid bilayer orientation, peptide bond geometry, ¹⁵N chemical
  shift tensor, and ¹⁵N-¹H dipolar coupling.
* **Fit** α-helix tilt, rotation, and order parameters to ¹⁵N chemical shifts and
  ¹⁵N-¹H dipolar couplings from 1D or 2D NMR experiments, including incomplete
  datasets.

Astrid provides:

* **Rust core** for fast calculations
* **Python API** for seamless library integration
* **Web interface** for interactive analysis

This is a work in progress and intended to supersede the
[pisa.py](https://github.com/weberdak/pisa.py) project.
The Rust library and command line interface are available now; the Python API and
web interface are not yet.

## Quickstart

### Install

Install the latest stable Rust by following the
[official instructions](https://www.rust-lang.org/tools/install), then compile and
install the `astrid` command:

```sh
git clone https://github.com/weberdak/astrid.git
cd astrid
cargo install --path .
astrid --help
```

To compile without installing, run `cargo build --release`. The program is then
`target/release/astrid` (`target\release\astrid.exe` on Windows).

### Prepare a peak list

The peak list is a CSV file **without a header**. Each line is a residue (one-letter
amino acid code and residue number), its ¹⁵N chemical shift in ppm and its ¹⁵N-¹H
dipolar coupling in kHz:

```text
I3,135.499,1.348
L8,94.699,1.011
F9,80.834,2.624
```

* One of the two values may be left empty, for example `L8,94.699,`.
* Negative dipolar couplings are converted to positive, with a warning.
* Residue codes must match `sequence`. They are not checked if it is empty.
* Residues outside the simulated range and repeated residues are errors.

### Write a parameter file

Save this as `sln.toml` next to a copy of the example peak list,
[sln.peaks.csv](tests/fixtures/sln.peaks.csv) (sarcolipin). Keys that are left out
take the defaults in [params.toml](assets/params.toml), which lists every option.

```toml
[file.in]
peak-list = "sln.peaks.csv"

[sample]
flip = 90.0
resnum-end = 31
resnum-ref = 6
sequence = "MGINTRELFLNFTIVLITVILMWLLVRSYQY"

[fit]
fit-tilt = true
fit-tilt-range = [20.0, 30.0]
fit-tilt-step = 0.2
fit-rotation = true
fit-rotation-range = [35.0, 55.0]
fit-rotation-step = 1.0
fit-order = true
fit-order-range = [0.8, 1.0]
fit-order-step = 0.02
resnum-exclude = [1, 3, 6, 7, 8, 9, 10, 11, 12, 13, 28, 29, 31]

[fit.errors]
fit-errors = true
replicates = 20
```

### Run

```sh
astrid sln.toml --verbose
```

This fits a tilt of 24.6°, a rotation of 47° and an order parameter of 0.90.

The log is always written to `file.out.log`. Add `--verbose` (or `-v`) after
the parameter file to display it in the console too. Warnings and errors are
always displayed.

Relative paths in the parameter file are resolved from the folder that contains
it. Existing output files are overwritten. Set a path to `""` to skip that file.

The outputs are set in `[file.out]`:

* `log` (`astrid.log`): parameters, warnings, best fit and fit errors
* `residues` (`residues.csv`): experimental and simulated peaks of each residue
* `fit` (`fit.csv`): RMSD of every combination searched (fits only)
* `wave` (`wave.csv`): simulated wave over one turn of the helix

### How fitting works

* Every combination of the enabled `tilt`, `rotation` and `order` ranges is searched.
  A parameter that is not fitted keeps its value from `[sample]`.
* The best fit has the lowest wheel RMSD: the mean of the residue RMSDs, leaving
  out `resnum-exclude`. Dipolar coupling deviations (kHz) are multiplied by 10 to
  match the scale of the chemical shift deviations (ppm).
* For fit errors, Gaussian noise with standard deviations `sigma-15n` and `sigma-dc`
  is added to the experimental peaks and each replicate is refitted. The reported
  values are the mean and standard deviation over the replicates. The same
  `random-seed` gives the same result.

## Library

Add Astrid to your `Cargo.toml`:

```toml
[dependencies]
astrid = { git = "https://github.com/weberdak/astrid" }
```

```rust
use astrid::{Params, Wheel};

let mut wheel = Wheel::new(Params::new());
wheel.update_tilt(30.0)?;
println!("{}", wheel.as_csv(6));
```

`Params`, `Residue` and `Wheel` are the main types. The `peak_list` and `fit` modules
provide the peak list validation and fitting used by the command line. Run
`cargo doc --open` for the full API.
