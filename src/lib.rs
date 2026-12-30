//! Simulate PISA wheels and fit them to oriented solid-state NMR data.
//!
//! ```
//! use astrid::{Params, Wheel};
//!
//! let mut wheel = Wheel::new(Params::new());
//! wheel.update_tilt(30.0)?;
//! println!("{}", wheel.as_csv(6));
//! # Ok::<(), astrid::ValidationError>(())
//! ```

pub mod fit;
mod matrix_a;
mod paf;
pub mod params;
mod peak;
pub mod peak_list;
pub mod residue;
pub mod wave;
pub mod wheel;

pub use params::{
    FitErrors, FitRange, OutputFiles, Params, ParamsError, ValidationError,
};
pub use residue::{Residue, ResidueData};
pub use wheel::Wheel;
