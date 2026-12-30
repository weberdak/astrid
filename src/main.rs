//! Command line interface to the Astrid library.

use astrid::fit::{self, ErrorEstimate, FitPoint};
use astrid::peak_list::parse_peak_list;
use astrid::{Params, Wheel};
use clap::{ArgAction, Parser};
use std::error::Error;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

/// Simulate PISA wheels and fit them to oriented solid-state NMR data.
#[derive(Parser)]
#[command(
    version,
    after_help = "Relative file paths in the TOML file are resolved from the folder \
                  that contains it."
)]
struct Cli {
    /// Parameter file (TOML), laid out as assets/params.toml
    #[arg(value_name = "TOML_FILE")]
    config: PathBuf,

    /// Also display the log in the console
    #[arg(
        short,
        long,
        action = ArgAction::Set,
        num_args = 0..=1,
        default_value_t = false,
        default_missing_value = "true"
    )]
    verbose: bool,
}

/// Writes messages to the log file and, if verbose, to the console
struct Log {
    file: Option<BufWriter<File>>,
    verbose: bool,
}

impl Log {
    fn line(&mut self, message: impl AsRef<str>) -> io::Result<()> {
        if self.verbose {
            writeln!(io::stdout(), "{}", message.as_ref())?;
        }
        if let Some(file) = &mut self.file {
            writeln!(file, "{}", message.as_ref())?;
        }
        Ok(())
    }

    /// Warnings and errors are displayed even when not verbose
    fn alert(&mut self, message: &str) -> io::Result<()> {
        eprintln!("{message}");
        if let Some(file) = &mut self.file {
            writeln!(file, "{message}")?;
        }
        Ok(())
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let mut log = Log {
        file: None,
        verbose: cli.verbose,
    };
    let result = run(&cli.config, &mut log).and_then(|()| {
        if let Some(file) = &mut log.file {
            file.flush()?;
        }
        Ok(())
    });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            // Nothing more can be done if the log cannot be written
            let _ = log.alert(&format!("Error: {error}"));
            ExitCode::FAILURE
        }
    }
}

fn run(config: &Path, log: &mut Log) -> Result<(), Box<dyn Error>> {
    let params =
        Params::read_toml(config).map_err(|e| format!("{}: {e}", config.display()))?;
    let folder = config.parent().unwrap_or(Path::new(""));
    let resolve = |path: &Option<PathBuf>| path.as_ref().map(|p| folder.join(p));
    let files = params.output_files().clone();

    if let Some(path) = resolve(&files.log) {
        let file = File::create(&path)
            .map_err(|e| format!("could not create {}: {e}", path.display()))?;
        log.file = Some(BufWriter::new(file));
    }
    log.line(format!("Astrid {}", env!("CARGO_PKG_VERSION")))?;
    log.line(format!("Parameter file: {}", config.display()))?;
    log.line("\nParameters:")?;
    log.line(params.to_toml_string()?)?;

    let text = match resolve(&params.peak_list().cloned()) {
        Some(path) => fs::read_to_string(&path)
            .map_err(|e| format!("could not read {}: {e}", path.display()))?,
        None => String::new(),
    };
    let peaks = parse_peak_list(&text, &params)?;
    for warning in &peaks.warnings {
        log.alert(&format!("Warning: {warning}"))?;
    }

    let fitting = [params.fit_tilt(), params.fit_rotation(), params.fit_order()]
        .iter()
        .any(|range| range.enabled);
    let mut wheel = Wheel::from_data(params, peaks.residue_data)?;

    if fitting {
        run_fit(&mut wheel, resolve(&files.fit).as_deref(), log)?;
    } else {
        log.line("Fitting is disabled; simulating with the given parameters.")?;
        if wheel.params().fit_errors().enabled {
            log.alert(
                "Warning: fit errors were requested but no parameter is being fitted",
            )?;
        }
    }

    log.line(format!("\nWheel RMSD: {:.4}", wheel.rmsd))?;
    log.line("\nResidues:")?;
    let residues = wheel.as_csv(6);
    log.line(&residues)?;

    if let Some(path) = resolve(&files.residues) {
        write(&path, &residues)?;
        log.line(format!("Residue data written to {}", path.display()))?;
    }
    if let Some(path) = resolve(&files.wave) {
        write(&path, &wave_csv(&wheel))?;
        log.line(format!("Wave data written to {}", path.display()))?;
    }
    Ok(())
}

/// Fit the wheel, leaving it at the best fit, and estimate errors if requested
fn run_fit(
    wheel: &mut Wheel,
    fit_file: Option<&Path>,
    log: &mut Log,
) -> Result<(), Box<dyn Error>> {
    let [tilts, rotations, orders] = fit::grid_size(wheel.params());
    log.line(format!(
        "Fitting {tilts} tilt x {rotations} rotation x {orders} order values"
    ))?;

    let mut table = fit_file.map(|_| String::from("Tilt,Rotation,Order,RMSD\n"));
    let best = fit::fit(wheel, |point| {
        if let Some(table) = &mut table {
            table.push_str(&format!(
                "{},{},{},{:.6}\n",
                number(point.tilt),
                number(point.rotation),
                number(point.order),
                point.rmsd
            ));
        }
    })?;
    log.line(format!("Best fit: {}", describe(&best)))?;

    if let (Some(path), Some(table)) = (fit_file, table) {
        write(path, &table)?;
        log.line(format!("Fit data written to {}", path.display()))?;
    }

    let settings = wheel.params().fit_errors();
    if settings.enabled {
        log.line(format!(
            "\nEstimating errors from {} replicates (seed {}, noise standard \
             deviations {} ppm and {} kHz)",
            settings.replicates,
            settings.random_seed,
            settings.sigma_15n,
            settings.sigma_dc
        ))?;
        let errors = fit::estimate_errors(wheel, &best)?;
        log_errors(&errors, log)?;
    }
    Ok(())
}

fn log_errors(errors: &ErrorEstimate, log: &mut Log) -> io::Result<()> {
    for (i, point) in errors.replicates.iter().enumerate() {
        log.line(format!("Replicate {}: {}", i + 1, describe(point)))?;
    }
    log.line("Fit errors (replicate mean +/- standard deviation):")?;
    for (name, statistics) in [
        ("Tilt", errors.tilt),
        ("Rotation", errors.rotation),
        ("Order", errors.order),
    ] {
        log.line(format!(
            "  {name}: {:.3} +/- {:.3}",
            statistics.mean, statistics.std_dev
        ))?;
    }
    Ok(())
}

fn describe(point: &FitPoint) -> String {
    format!(
        "tilt = {}, rotation = {}, order = {}, RMSD = {:.4}",
        number(point.tilt),
        number(point.rotation),
        number(point.order),
        point.rmsd
    )
}

/// Remove floating point rounding noise from a grid value
fn number(value: f64) -> f64 {
    (value * 1e6).round() / 1e6
}

fn wave_csv(wheel: &Wheel) -> String {
    let num_points = 360_u32.div_ceil(wheel.params().interpolation());
    let mut csv = String::from("Rotation,Shift,Coupling\n");
    for (rotation, shift, coupling) in wheel.wave(num_points as usize).data {
        // Couplings are reported as magnitudes, like the experimental values
        csv.push_str(&format!(
            "{},{shift:.4},{:.4}\n",
            number(rotation.to_degrees()),
            coupling.abs()
        ));
    }
    csv
}

fn write(path: &Path, text: &str) -> Result<(), String> {
    fs::write(path, text)
        .map_err(|e| format!("could not write {}: {e}", path.display()))
}
