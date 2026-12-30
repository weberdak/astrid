//! Reading and writing [`Params`] as TOML, using the layout of `params.toml`.

use std::error::Error;
use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use toml_edit::{DocumentMut, Item, Table};

use super::{FitErrors, FitRange, OutputFiles, Params, ValidationError};

/// The default parameter file, which supplies the comments for written files
const TEMPLATE: &str = include_str!("../../assets/params.toml");

/// Replace the values in `target` with those in `source`, keeping its comments
fn copy_values(source: &Table, target: &mut Table) {
    for (key, item) in source {
        match (item, &mut target[key]) {
            (Item::Table(source), Item::Table(target)) => copy_values(source, target),
            (Item::Value(source), Item::Value(target)) => {
                let decor = target.decor().clone();
                *target = source.clone();
                *target.decor_mut() = decor;
            }
            _ => unreachable!("params.toml is missing `{key}`"),
        }
    }
}

/// Error raised when reading or writing a parameter file
#[derive(Debug)]
pub enum ParamsError {
    Io(std::io::Error),
    Parse(toml::de::Error),
    Serialize(toml::ser::Error),
    Validation(ValidationError),
}

impl fmt::Display for ParamsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => write!(f, "could not access parameter file: {e}"),
            Self::Parse(e) => write!(f, "could not parse parameters: {e}"),
            Self::Serialize(e) => write!(f, "could not serialize parameters: {e}"),
            Self::Validation(e) => e.fmt(f),
        }
    }
}

impl Error for ParamsError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::Parse(e) => Some(e),
            Self::Serialize(e) => Some(e),
            Self::Validation(e) => Some(e),
        }
    }
}

impl From<std::io::Error> for ParamsError {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e)
    }
}

impl From<toml::de::Error> for ParamsError {
    fn from(e: toml::de::Error) -> Self {
        Self::Parse(e)
    }
}

impl From<toml::ser::Error> for ParamsError {
    fn from(e: toml::ser::Error) -> Self {
        Self::Serialize(e)
    }
}

impl From<ValidationError> for ParamsError {
    fn from(e: ValidationError) -> Self {
        Self::Validation(e)
    }
}

/// Declares a TOML table whose missing keys take their values from [`Params::new`]
macro_rules! table {
    ($name:ident, $($section:ident).+, { $($(#[$meta:meta])* $field:ident: $ty:ty),* $(,)? }) => {
        #[derive(Serialize, Deserialize)]
        #[serde(default, rename_all = "kebab-case", deny_unknown_fields)]
        struct $name {
            $($(#[$meta])* $field: $ty,)*
        }

        impl Default for $name {
            fn default() -> Self {
                Document::from(&Params::new()).$($section).+
            }
        }
    };
}

#[derive(Default, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Document {
    file: FileTable,
    sample: SampleTable,
    helix: HelixTable,
    pas: PasTable,
    dipolar: DipolarTable,
    fit: FitTable,
}

#[derive(Default, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct FileTable {
    #[serde(rename = "in")]
    input: InputTable,
    out: OutputTable,
}

table!(InputTable, file.input, { peak_list: String });

table!(OutputTable, file.out, {
    wave: String,
    log: String,
    residues: String,
    fit: String,
});

table!(SampleTable, sample, {
    tilt: f64,
    rotation: f64,
    order: f64,
    flip: f64,
    resnum_start: usize,
    resnum_end: usize,
    resnum_ref: usize,
    interpolation: u32,
    sequence: String,
});

table!(HelixTable, helix, {
    dihe_phi: f64,
    dihe_psi: f64,
    bond_ca_c: f64,
    bond_c_n: f64,
    bond_n_ca: f64,
    angl_ca_c_n: f64,
    angl_c_n_ca: f64,
    angl_n_ca_c: f64,
    angl_ca_n_h: f64,
});

table!(PasTable, pas, {
    beta: f64,
    delta_xx: f64,
    delta_yy: f64,
    delta_zz: f64,
});

table!(DipolarTable, dipolar, { coupling: f64 });

table!(FitTable, fit, {
    fit_tilt: bool,
    fit_tilt_range: [f64; 2],
    fit_tilt_step: f64,
    fit_rotation: bool,
    fit_rotation_range: [f64; 2],
    fit_rotation_step: f64,
    fit_order: bool,
    fit_order_range: [f64; 2],
    fit_order_step: f64,
    resnum_exclude: Vec<usize>,
    errors: ErrorsTable,
});

table!(ErrorsTable, fit.errors, {
    fit_errors: bool,
    replicates: usize,
    random_seed: u64,
    sigma_15n: f64,
    sigma_dc: f64,
});

fn path_to_string(path: &Option<PathBuf>) -> String {
    path.as_ref()
        .map(|p| p.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn string_to_path(path: String) -> Option<PathBuf> {
    (!path.is_empty()).then(|| PathBuf::from(path))
}

impl From<&Params> for Document {
    fn from(params: &Params) -> Self {
        Self {
            file: FileTable {
                input: InputTable {
                    peak_list: path_to_string(&params.peak_list),
                },
                out: OutputTable {
                    wave: path_to_string(&params.output_files.wave),
                    log: path_to_string(&params.output_files.log),
                    residues: path_to_string(&params.output_files.residues),
                    fit: path_to_string(&params.output_files.fit),
                },
            },
            sample: SampleTable {
                tilt: params.tilt,
                rotation: params.rotation,
                order: params.order,
                flip: params.flip,
                resnum_start: params.resnum_start,
                resnum_end: params.resnum_end,
                resnum_ref: params.resnum_ref,
                interpolation: params.interpolation,
                sequence: params.sequence.clone(),
            },
            helix: HelixTable {
                dihe_phi: params.phi,
                dihe_psi: params.psi,
                bond_ca_c: params.ca_c,
                bond_c_n: params.c_n,
                bond_n_ca: params.n_ca,
                angl_ca_c_n: params.ca_c_n,
                angl_c_n_ca: params.c_n_ca,
                angl_n_ca_c: params.n_ca_c,
                angl_ca_n_h: params.ca_n_h,
            },
            pas: PasTable {
                beta: params.beta,
                delta_xx: params.delta_xx,
                delta_yy: params.delta_yy,
                delta_zz: params.delta_zz,
            },
            dipolar: DipolarTable {
                coupling: params.coupling,
            },
            fit: FitTable {
                fit_tilt: params.fit_tilt.enabled,
                fit_tilt_range: [params.fit_tilt.min, params.fit_tilt.max],
                fit_tilt_step: params.fit_tilt.step,
                fit_rotation: params.fit_rotation.enabled,
                fit_rotation_range: [params.fit_rotation.min, params.fit_rotation.max],
                fit_rotation_step: params.fit_rotation.step,
                fit_order: params.fit_order.enabled,
                fit_order_range: [params.fit_order.min, params.fit_order.max],
                fit_order_step: params.fit_order.step,
                resnum_exclude: params.resnum_exclude.clone(),
                errors: ErrorsTable {
                    fit_errors: params.fit_errors.enabled,
                    replicates: params.fit_errors.replicates,
                    random_seed: params.fit_errors.random_seed,
                    sigma_15n: params.fit_errors.sigma_15n,
                    sigma_dc: params.fit_errors.sigma_dc,
                },
            },
        }
    }
}

impl TryFrom<Document> for Params {
    type Error = ValidationError;

    fn try_from(doc: Document) -> Result<Self, Self::Error> {
        let Document {
            file,
            sample,
            helix,
            pas,
            dipolar,
            fit,
        } = doc;
        let mut params = Params::new();

        params.set_peak_list(string_to_path(file.input.peak_list));
        params.set_output_files(OutputFiles {
            wave: string_to_path(file.out.wave),
            log: string_to_path(file.out.log),
            residues: string_to_path(file.out.residues),
            fit: string_to_path(file.out.fit),
        });

        params.set_tilt_deg(sample.tilt)?;
        params.set_rotation_deg(sample.rotation)?;
        params.set_order(sample.order)?;
        params.set_flip_deg(sample.flip)?;
        // The residue range must be set before the sequence, whose length depends on it
        params.set_resnum_range(
            sample.resnum_start,
            sample.resnum_end,
            sample.resnum_ref,
        )?;
        params.set_sequence(&sample.sequence)?;
        params.set_interpolation(sample.interpolation)?;

        params.set_phi_deg(helix.dihe_phi)?;
        params.set_psi_deg(helix.dihe_psi)?;
        params.set_ca_c(helix.bond_ca_c)?;
        params.set_c_n(helix.bond_c_n)?;
        params.set_n_ca(helix.bond_n_ca)?;
        params.set_ca_c_n_deg(helix.angl_ca_c_n)?;
        params.set_c_n_ca_deg(helix.angl_c_n_ca)?;
        params.set_n_ca_c_deg(helix.angl_n_ca_c)?;
        params.set_ca_n_h_deg(helix.angl_ca_n_h)?;

        params.set_beta_deg(pas.beta)?;
        params.set_delta_xx(pas.delta_xx)?;
        params.set_delta_yy(pas.delta_yy)?;
        params.set_delta_zz(pas.delta_zz)?;
        params.set_coupling(dipolar.coupling)?;

        params.set_fit_tilt(FitRange {
            enabled: fit.fit_tilt,
            min: fit.fit_tilt_range[0],
            max: fit.fit_tilt_range[1],
            step: fit.fit_tilt_step,
        })?;
        params.set_fit_rotation(FitRange {
            enabled: fit.fit_rotation,
            min: fit.fit_rotation_range[0],
            max: fit.fit_rotation_range[1],
            step: fit.fit_rotation_step,
        })?;
        params.set_fit_order(FitRange {
            enabled: fit.fit_order,
            min: fit.fit_order_range[0],
            max: fit.fit_order_range[1],
            step: fit.fit_order_step,
        })?;
        params.set_resnum_exclude(fit.resnum_exclude);
        params.set_fit_errors(FitErrors {
            enabled: fit.errors.fit_errors,
            replicates: fit.errors.replicates,
            random_seed: fit.errors.random_seed,
            sigma_15n: fit.errors.sigma_15n,
            sigma_dc: fit.errors.sigma_dc,
        })?;

        Ok(params)
    }
}

impl Params {
    /// Parse parameters from TOML. Missing keys take their default values.
    pub fn from_toml_str(toml: &str) -> Result<Self, ParamsError> {
        let document: Document = toml::from_str(toml)?;
        Ok(Self::try_from(document)?)
    }

    /// Serialize all parameters to TOML, commented as in `params.toml`
    pub fn to_toml_string(&self) -> Result<String, ParamsError> {
        let values: DocumentMut = toml::to_string(&Document::from(self))?
            .parse()
            .expect("serialized parameters are valid TOML");
        let mut document: DocumentMut =
            TEMPLATE.parse().expect("params.toml is valid TOML");
        copy_values(values.as_table(), document.as_table_mut());
        Ok(document.to_string())
    }

    /// Read parameters from a TOML file
    pub fn read_toml(path: impl AsRef<Path>) -> Result<Self, ParamsError> {
        Self::from_toml_str(&fs::read_to_string(path)?)
    }

    /// Write parameters to a TOML file
    pub fn write_toml(&self, path: impl AsRef<Path>) -> Result<(), ParamsError> {
        fs::write(path, self.to_toml_string()?)?;
        Ok(())
    }
}
