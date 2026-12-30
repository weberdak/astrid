// Several parameters and accessors are not consumed by the program yet.
#![allow(dead_code)]

mod io;

use std::error::Error;
use std::fmt;
use std::path::PathBuf;

#[allow(unused_imports)]
pub use io::ParamsError;

/// One-letter codes of the standard amino acids
const AMINO_ACIDS: &str = "ACDEFGHIKLMNPQRSTVWY";

/// A parameter value that is out of range or inconsistent with other parameters
#[derive(Clone, Debug, PartialEq)]
pub struct ValidationError {
    /// TOML key of the invalid parameter, such as `sample.flip`
    pub parameter: &'static str,
    /// Reason the value was rejected
    pub message: String,
}

impl ValidationError {
    fn new(parameter: &'static str, message: impl Into<String>) -> Self {
        Self {
            parameter,
            message: message.into(),
        }
    }
}

impl fmt::Display for ValidationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "invalid {}: {}", self.parameter, self.message)
    }
}

impl Error for ValidationError {}

/// Output files. `None` means the file is not requested.
#[derive(Clone, Debug, PartialEq)]
pub struct OutputFiles {
    /// Wave data (CSV)
    pub wave: Option<PathBuf>,
    /// Detailed log for simulation and fitting (text)
    pub log: Option<PathBuf>,
    /// Experimental and simulated data for each residue (CSV)
    pub residues: Option<PathBuf>,
    /// RMSD for each tilt, rotation and order combination (CSV)
    pub fit: Option<PathBuf>,
}

/// Grid search settings for one fitted parameter
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FitRange {
    /// Whether to fit this parameter
    pub enabled: bool,
    /// Lower bound of the search range
    pub min: f64,
    /// Upper bound of the search range
    pub max: f64,
    /// Search step size
    pub step: f64,
}

/// Settings for the estimation of fitting errors
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FitErrors {
    /// Whether to estimate fitting errors
    pub enabled: bool,
    /// Number of replicate fits to use for error estimation
    pub replicates: usize,
    /// Seed to randomise peak positions for each replicate
    pub random_seed: u64,
    /// Average FWHM of peaks in 15N dimension in ppm
    pub sigma_15n: f64,
    /// Average FWHM of peaks in 15N-1H dipolar coupling dimension in kHz
    pub sigma_dc: f64,
}

/// All user-defined inputs.
///
/// Fields are private so that every change is validated by a setter. Angles are
/// stored in degrees and can be read in degrees or radians.
#[derive(Clone, Debug, PartialEq)]
pub struct Params {
    peak_list: Option<PathBuf>,
    output_files: OutputFiles,
    tilt: f64,
    rotation: f64,
    order: f64,
    flip: f64,
    resnum_start: usize,
    resnum_end: usize,
    resnum_ref: usize,
    interpolation: u32,
    sequence: String,
    phi: f64,
    psi: f64,
    ca_c: f64,
    c_n: f64,
    n_ca: f64,
    ca_c_n: f64,
    c_n_ca: f64,
    n_ca_c: f64,
    ca_n_h: f64,
    beta: f64,
    delta_xx: f64,
    delta_yy: f64,
    delta_zz: f64,
    coupling: f64,
    fit_tilt: FitRange,
    fit_rotation: FitRange,
    fit_order: FitRange,
    resnum_exclude: Vec<usize>,
    fit_errors: FitErrors,
}

impl Default for Params {
    fn default() -> Self {
        Self::new()
    }
}

/// Degree and radian getters, and a range-checked setter, for an angle
macro_rules! angle {
    ($doc:literal, $key:literal, $field:ident, $deg:ident, $rad:ident, $set:ident,
     $min:literal, $max:literal) => {
        #[doc = concat!($doc, " in degrees")]
        pub fn $deg(&self) -> f64 {
            self.$field
        }

        #[doc = concat!($doc, " in radians")]
        pub fn $rad(&self) -> f64 {
            self.$field.to_radians()
        }

        #[doc = concat!("Set the ", $doc, " in degrees, from ", $min, " to ", $max)]
        pub fn $set(&mut self, degrees: f64) -> Result<(), ValidationError> {
            self.$field = in_range($key, degrees, $min, $max)?;
            Ok(())
        }
    };
}

/// Getter and validated setter for a number
macro_rules! number {
    ($doc:literal, $key:literal, $field:ident, $set:ident, $check:ident) => {
        #[doc = $doc]
        pub fn $field(&self) -> f64 {
            self.$field
        }

        #[doc = concat!("Set the ", $doc)]
        pub fn $set(&mut self, value: f64) -> Result<(), ValidationError> {
            self.$field = $check($key, value)?;
            Ok(())
        }
    };
}

impl Params {
    /// Create the default parameter set, from Weber et al. (2020)
    /// https://doi.org/10.1093/bioinformatics/btaa019
    pub fn new() -> Self {
        Self {
            peak_list: None,
            output_files: OutputFiles {
                wave: Some("wave.csv".into()),
                log: Some("astrid.log".into()),
                residues: Some("residues.csv".into()),
                fit: Some("fit.csv".into()),
            },
            tilt: 20.0,
            rotation: 0.0,
            order: 1.0,
            flip: 0.0,
            resnum_start: 1,
            resnum_end: 18,
            resnum_ref: 1,
            interpolation: 25,
            sequence: String::new(),
            phi: -63.0,
            psi: -42.0,
            ca_c: 1.52,
            c_n: 1.35,
            n_ca: 1.45,
            ca_c_n: 117.5,
            c_n_ca: 124.0,
            n_ca_c: 107.4,
            ca_n_h: 116.0,
            beta: 17.0,
            delta_xx: 57.3,
            delta_yy: 81.2,
            delta_zz: 228.1,
            coupling: 10.735,
            fit_tilt: FitRange {
                enabled: false,
                min: 0.0,
                max: 90.0,
                step: 1.0,
            },
            fit_rotation: FitRange {
                enabled: false,
                min: 0.0,
                max: 360.0,
                step: 4.0,
            },
            fit_order: FitRange {
                enabled: false,
                min: 0.5,
                max: 1.0,
                step: 0.05,
            },
            resnum_exclude: Vec::new(),
            fit_errors: FitErrors {
                enabled: false,
                replicates: 10,
                random_seed: 42,
                sigma_15n: 1.6,
                sigma_dc: 0.4,
            },
        }
    }

    /// Create with parameters from the original derivation by Denny et al. (2001).
    /// Parameters not defined there take their default values.
    /// https://doi.org/10.1006/jmre.2001.2405
    pub fn from_denny() -> Self {
        Self {
            tilt: 35.0,
            rotation: -10.0,
            phi: -65.0,
            psi: -40.0,
            ca_c: 1.53,
            c_n: 1.34,
            n_ca: 1.45,
            ca_c_n: 115.0,
            c_n_ca: 121.0,
            n_ca_c: 110.0,
            ca_n_h: 117.0,
            beta: 17.0,
            delta_xx: 31.0,
            delta_yy: 55.0,
            delta_zz: 202.0,
            coupling: 11.335,
            ..Self::new()
        }
    }

    /// Helix tilt angle in degrees
    pub fn tilt_deg(&self) -> f64 {
        self.tilt
    }

    /// Helix tilt angle in radians
    pub fn tilt_rad(&self) -> f64 {
        self.tilt.to_radians()
    }

    /// Set the helix tilt angle in degrees. Any finite angle is folded into 0-90.
    pub fn set_tilt_deg(&mut self, degrees: f64) -> Result<(), ValidationError> {
        let normalised = finite("sample.tilt", degrees)?.rem_euclid(360.0);
        let mirrored = if normalised > 180.0 {
            360.0 - normalised
        } else {
            normalised
        };
        self.tilt = if mirrored > 90.0 {
            180.0 - mirrored
        } else {
            mirrored
        };
        Ok(())
    }

    /// Azimuthal angle at `resnum-ref` in degrees
    pub fn rotation_deg(&self) -> f64 {
        self.rotation
    }

    /// Azimuthal angle at `resnum-ref` in radians
    pub fn rotation_rad(&self) -> f64 {
        self.rotation.to_radians()
    }

    /// Set the azimuthal angle at `resnum-ref` in degrees
    pub fn set_rotation_deg(&mut self, degrees: f64) -> Result<(), ValidationError> {
        self.rotation = finite("sample.rotation", degrees)?;
        Ok(())
    }

    /// Order parameter of rigid-body helix motion
    pub fn order(&self) -> f64 {
        self.order
    }

    /// Set the order parameter of rigid-body helix motion, from 0 to 1
    pub fn set_order(&mut self, order: f64) -> Result<(), ValidationError> {
        self.order = in_range("sample.order", order, 0.0, 1.0)?;
        Ok(())
    }

    angle!(
        "angle of bilayer normal to magnetic field",
        "sample.flip",
        flip,
        flip_deg,
        flip_rad,
        set_flip_deg,
        0.0,
        90.0
    );

    /// Scaling of the anisotropic terms by the flip angle and order parameter
    pub fn scalar(&self) -> f64 {
        0.5 * (3.0 * self.flip_rad().cos().powi(2) - 1.0) * self.order
    }

    /// First residue number to simulate
    pub fn resnum_start(&self) -> usize {
        self.resnum_start
    }

    /// Last residue number to simulate
    pub fn resnum_end(&self) -> usize {
        self.resnum_end
    }

    /// Residue at which the azimuthal angle is defined
    pub fn resnum_ref(&self) -> usize {
        self.resnum_ref
    }

    /// Number of residues to simulate
    pub fn num_residues(&self) -> usize {
        self.resnum_end - self.resnum_start + 1
    }

    /// Set the first, last and reference residue numbers together
    pub fn set_resnum_range(
        &mut self,
        start: usize,
        end: usize,
        reference: usize,
    ) -> Result<(), ValidationError> {
        if end < start {
            return Err(ValidationError::new(
                "sample.resnum-end",
                format!("{end} is less than resnum-start ({start})"),
            ));
        }
        if !(start..=end).contains(&reference) {
            return Err(ValidationError::new(
                "sample.resnum-ref",
                format!("{reference} is outside residues {start} to {end}"),
            ));
        }
        check_sequence_length(&self.sequence, end - start + 1)?;
        self.resnum_start = start;
        self.resnum_end = end;
        self.resnum_ref = reference;
        Ok(())
    }

    /// Set the residue at which the azimuthal angle is defined
    pub fn set_resnum_ref(&mut self, reference: usize) -> Result<(), ValidationError> {
        self.set_resnum_range(self.resnum_start, self.resnum_end, reference)
    }

    /// Check that a residue number is one of the simulated residues
    pub fn validate_resnum(&self, resnum: usize) -> Result<(), ValidationError> {
        if (self.resnum_start..=self.resnum_end).contains(&resnum) {
            Ok(())
        } else {
            Err(ValidationError::new(
                "resnum",
                format!(
                    "{resnum} is outside residues {} to {}",
                    self.resnum_start, self.resnum_end
                ),
            ))
        }
    }

    /// Check that indices relative to `resnum-ref` cover every simulated residue,
    /// in order
    pub fn validate_residue_indices(
        &self,
        indices: impl IntoIterator<Item = isize>,
    ) -> Result<(), ValidationError> {
        let first = self.resnum_start as isize - self.resnum_ref as isize;
        let last = self.resnum_end as isize - self.resnum_ref as isize;
        if indices.into_iter().eq(first..=last) {
            Ok(())
        } else {
            Err(ValidationError::new(
                "residue data",
                format!("indices must run from {first} to {last}"),
            ))
        }
    }

    /// Calculate a wave point every N degrees
    pub fn interpolation(&self) -> u32 {
        self.interpolation
    }

    /// Set the wave point spacing in degrees, from 1 to 360
    pub fn set_interpolation(&mut self, degrees: u32) -> Result<(), ValidationError> {
        if !(1..=360).contains(&degrees) {
            return Err(ValidationError::new(
                "sample.interpolation",
                format!("{degrees} is outside 1 to 360"),
            ));
        }
        self.interpolation = degrees;
        Ok(())
    }

    /// Single-letter amino acid sequence of simulated residues (empty if not given)
    pub fn sequence(&self) -> &str {
        &self.sequence
    }

    /// Set the sequence, which must be empty or have one letter per simulated residue
    pub fn set_sequence(&mut self, sequence: &str) -> Result<(), ValidationError> {
        if let Some(code) = sequence.chars().find(|&c| !AMINO_ACIDS.contains(c)) {
            return Err(ValidationError::new(
                "sample.sequence",
                format!("'{code}' is not a one-letter amino acid code"),
            ));
        }
        check_sequence_length(sequence, self.num_residues())?;
        self.sequence = sequence.to_string();
        Ok(())
    }

    angle!(
        "φ dihedral angle for an ideal helix",
        "helix.dihe-phi",
        phi,
        phi_deg,
        phi_rad,
        set_phi_deg,
        -180.0,
        180.0
    );
    angle!(
        "ψ dihedral angle for an ideal helix",
        "helix.dihe-psi",
        psi,
        psi_deg,
        psi_rad,
        set_psi_deg,
        -180.0,
        180.0
    );

    number!(
        "Cα-C bond length in angstroms",
        "helix.bond-ca-c",
        ca_c,
        set_ca_c,
        non_negative
    );
    number!(
        "C-N bond length in angstroms",
        "helix.bond-c-n",
        c_n,
        set_c_n,
        non_negative
    );
    number!(
        "N-Cα bond length in angstroms",
        "helix.bond-n-ca",
        n_ca,
        set_n_ca,
        non_negative
    );

    angle!(
        "Cα-C-N bond angle",
        "helix.angl-ca-c-n",
        ca_c_n,
        ca_c_n_deg,
        ca_c_n_rad,
        set_ca_c_n_deg,
        0.0,
        180.0
    );
    angle!(
        "C-N-Cα bond angle",
        "helix.angl-c-n-ca",
        c_n_ca,
        c_n_ca_deg,
        c_n_ca_rad,
        set_c_n_ca_deg,
        0.0,
        180.0
    );
    angle!(
        "N-Cα-C bond angle",
        "helix.angl-n-ca-c",
        n_ca_c,
        n_ca_c_deg,
        n_ca_c_rad,
        set_n_ca_c_deg,
        0.0,
        180.0
    );
    angle!(
        "Cα-N-H bond angle",
        "helix.angl-ca-n-h",
        ca_n_h,
        ca_n_h_deg,
        ca_n_h_rad,
        set_ca_n_h_deg,
        0.0,
        180.0
    );
    angle!(
        "beta rotation of the 15N PAS from amide plane",
        "pas.beta",
        beta,
        beta_deg,
        beta_rad,
        set_beta_deg,
        0.0,
        180.0
    );

    number!(
        "smallest component of the 15N CSA tensor in ppm",
        "pas.delta-xx",
        delta_xx,
        set_delta_xx,
        finite
    );
    number!(
        "intermediate component of the 15N CSA tensor in ppm",
        "pas.delta-yy",
        delta_yy,
        set_delta_yy,
        finite
    );
    number!(
        "largest component of the 15N CSA tensor in ppm",
        "pas.delta-zz",
        delta_zz,
        set_delta_zz,
        finite
    );

    /// Isotropic chemical shift calculated from the 15N CSA tensor in ppm
    pub fn shift_iso(&self) -> f64 {
        (self.delta_xx + self.delta_yy + self.delta_zz) / 3.0
    }

    number!(
        "dipolar coupling constant for the 15N-1H bond in kHz",
        "dipolar.coupling",
        coupling,
        set_coupling,
        non_negative
    );

    /// Peak list (CSV)
    pub fn peak_list(&self) -> Option<&PathBuf> {
        self.peak_list.as_ref()
    }

    /// Set or unset the peak list
    pub fn set_peak_list(&mut self, path: Option<PathBuf>) {
        self.peak_list = path;
    }

    /// Output files
    pub fn output_files(&self) -> &OutputFiles {
        &self.output_files
    }

    /// Set the output files
    pub fn set_output_files(&mut self, files: OutputFiles) {
        self.output_files = files;
    }

    /// Tilt angle fitting, in degrees
    pub fn fit_tilt(&self) -> FitRange {
        self.fit_tilt
    }

    /// Set tilt angle fitting, with a search range within 0 to 90 degrees
    pub fn set_fit_tilt(&mut self, fit: FitRange) -> Result<(), ValidationError> {
        let keys = ["fit.fit-tilt-range", "fit.fit-tilt-step"];
        self.fit_tilt = check_fit_range(keys, fit, 0.0, 90.0)?;
        Ok(())
    }

    /// Azimuthal angle fitting, in degrees
    pub fn fit_rotation(&self) -> FitRange {
        self.fit_rotation
    }

    /// Set azimuthal angle fitting, with a search range within 0 to 360 degrees
    pub fn set_fit_rotation(&mut self, fit: FitRange) -> Result<(), ValidationError> {
        let keys = ["fit.fit-rotation-range", "fit.fit-rotation-step"];
        self.fit_rotation = check_fit_range(keys, fit, 0.0, 360.0)?;
        Ok(())
    }

    /// Order parameter fitting
    pub fn fit_order(&self) -> FitRange {
        self.fit_order
    }

    /// Set order parameter fitting, with a search range within 0 to 1
    pub fn set_fit_order(&mut self, fit: FitRange) -> Result<(), ValidationError> {
        let keys = ["fit.fit-order-range", "fit.fit-order-step"];
        self.fit_order = check_fit_range(keys, fit, 0.0, 1.0)?;
        Ok(())
    }

    /// Experimental residue numbers to exclude from fitting
    pub fn resnum_exclude(&self) -> &[usize] {
        &self.resnum_exclude
    }

    /// Set the experimental residue numbers to exclude from fitting
    pub fn set_resnum_exclude(&mut self, resnums: Vec<usize>) {
        self.resnum_exclude = resnums;
    }

    /// Settings for the estimation of fitting errors
    pub fn fit_errors(&self) -> FitErrors {
        self.fit_errors
    }

    /// Set the settings for the estimation of fitting errors
    pub fn set_fit_errors(&mut self, errors: FitErrors) -> Result<(), ValidationError> {
        if errors.replicates == 0 {
            return Err(ValidationError::new(
                "fit.errors.replicates",
                "must be at least 1",
            ));
        }
        non_negative("fit.errors.sigma-15n", errors.sigma_15n)?;
        non_negative("fit.errors.sigma-dc", errors.sigma_dc)?;
        self.fit_errors = errors;
        Ok(())
    }
}

fn finite(parameter: &'static str, value: f64) -> Result<f64, ValidationError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ValidationError::new(
            parameter,
            format!("{value} is not a finite number"),
        ))
    }
}

fn non_negative(parameter: &'static str, value: f64) -> Result<f64, ValidationError> {
    in_range(parameter, value, 0.0, f64::MAX)
}

fn in_range(
    parameter: &'static str,
    value: f64,
    min: f64,
    max: f64,
) -> Result<f64, ValidationError> {
    if (min..=max).contains(&finite(parameter, value)?) {
        Ok(value)
    } else {
        let message = if max == f64::MAX {
            format!("{value} must be at least {min}")
        } else {
            format!("{value} is outside {min} to {max}")
        };
        Err(ValidationError::new(parameter, message))
    }
}

fn check_sequence_length(
    sequence: &str,
    num_residues: usize,
) -> Result<(), ValidationError> {
    if sequence.is_empty() || sequence.len() == num_residues {
        Ok(())
    } else {
        Err(ValidationError::new(
            "sample.sequence",
            format!("has {} letters for {num_residues} residues", sequence.len()),
        ))
    }
}

fn check_fit_range(
    [range_key, step_key]: [&'static str; 2],
    fit: FitRange,
    lower: f64,
    upper: f64,
) -> Result<FitRange, ValidationError> {
    in_range(range_key, fit.min, lower, upper)?;
    in_range(range_key, fit.max, lower, upper)?;
    if fit.min > fit.max {
        return Err(ValidationError::new(
            range_key,
            format!("minimum {} exceeds maximum {}", fit.min, fit.max),
        ));
    }
    if finite(step_key, fit.step)? <= 0.0 {
        return Err(ValidationError::new(step_key, "must be greater than 0"));
    }
    Ok(fit)
}

#[cfg(test)]
mod tests {
    use super::*;

    const DEFAULT_TOML: &str = include_str!("../assets/params.toml");

    #[test]
    fn test_new_matches_default_toml() {
        assert_eq!(Params::from_toml_str(DEFAULT_TOML).unwrap(), Params::new());
    }

    #[test]
    fn test_invalid_value_is_rejected_and_not_stored() {
        let mut params = Params::new();
        for value in [-0.1, 1.1, f64::NAN] {
            let error = params.set_order(value).unwrap_err();
            assert_eq!(error.parameter, "sample.order");
        }
        assert_eq!(params, Params::new());
    }

    #[test]
    fn test_residue_range_and_sequence_stay_consistent() {
        let mut params = Params::new();
        assert!(params.set_resnum_range(5, 4, 5).is_err());
        assert!(params.set_resnum_range(2, 4, 1).is_err());
        params.set_resnum_range(2, 4, 3).unwrap();
        assert!(params.set_sequence("AC").is_err());
        assert!(params.set_sequence("ACB").is_err());
        params.set_sequence("ACD").unwrap();
        assert!(params.set_resnum_range(2, 5, 3).is_err());
    }

    #[test]
    fn test_missing_toml_values_take_defaults() {
        let text = "[sample]\ntilt = 30.0\n[fit.errors]\nreplicates = 3\n";
        let params = Params::from_toml_str(text).unwrap();
        let mut expected = Params::new();
        expected.set_tilt_deg(30.0).unwrap();
        expected.fit_errors.replicates = 3;
        assert_eq!(params, expected);
    }

    #[test]
    fn test_bad_toml_is_rejected() {
        assert!(matches!(
            Params::from_toml_str("[sample]\nflip = 91.0\n"),
            Err(ParamsError::Validation(error)) if error.parameter == "sample.flip"
        ));
        assert!(matches!(
            Params::from_toml_str("[sample]\ntlit = 30.0\n"),
            Err(ParamsError::Parse(_))
        ));
    }

    #[test]
    fn test_written_toml_keeps_comments() {
        let template = DEFAULT_TOML;
        let mut params = Params::new();
        assert_eq!(params.to_toml_string().unwrap(), template);

        params.set_tilt_deg(30.0).unwrap();
        assert_eq!(
            params.to_toml_string().unwrap(),
            template.replace("tilt = 20.0 #", "tilt = 30.0 #")
        );
    }

    #[test]
    fn test_toml_file_round_trip() {
        let mut params = Params::from_denny();
        params.set_resnum_range(3, 5, 4).unwrap();
        params.set_sequence("LVM").unwrap();
        params.set_peak_list(Some("peaks.csv".into()));
        params.set_resnum_exclude(vec![4]);
        let mut files = params.output_files().clone();
        files.log = None;
        params.set_output_files(files);

        let path = std::env::temp_dir()
            .join(format!("astrid-params-{}.toml", std::process::id()));
        params.write_toml(&path).unwrap();
        let read = Params::read_toml(&path);
        std::fs::remove_file(&path).unwrap();
        assert_eq!(read.unwrap(), params);
    }
}
