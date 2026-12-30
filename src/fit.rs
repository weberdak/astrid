//! Brute-force fitting of tilt, rotation and order, and estimation of fitting errors.

use crate::params::{FitRange, Params, ValidationError};
use crate::wheel::Wheel;
use rand_chacha::{ChaCha8Rng, rand_core::SeedableRng};
use rand_distr::{Distribution, Normal};

/// One combination of the fitted parameters and the wheel RMSD it gives
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FitPoint {
    /// Helix tilt angle in degrees
    pub tilt: f64,
    /// Azimuthal angle at `resnum-ref` in degrees
    pub rotation: f64,
    /// Order parameter of rigid-body helix motion
    pub order: f64,
    /// Wheel RMSD
    pub rmsd: f64,
}

/// Mean and standard deviation of one parameter over the replicates
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Statistics {
    pub mean: f64,
    pub std_dev: f64,
}

/// Fitting errors estimated from replicate fits of randomised peak positions
#[derive(Clone, Debug, PartialEq)]
pub struct ErrorEstimate {
    /// Best fit of each replicate
    pub replicates: Vec<FitPoint>,
    pub tilt: Statistics,
    /// Azimuthal angle statistics, which account for wrapping at 360 degrees
    pub rotation: Statistics,
    pub order: Statistics,
}

/// Number of values searched for tilt, rotation and order
pub fn grid_size(params: &Params) -> [usize; 3] {
    grids(params).map(|values| values.len())
}

/// Search every combination of the enabled fit ranges for the lowest wheel RMSD.
/// Parameters that are not fitted keep their current values.
///
/// The wheel is left at the best fit. `on_point` is called for every combination.
pub fn fit(
    wheel: &mut Wheel,
    mut on_point: impl FnMut(&FitPoint),
) -> Result<FitPoint, ValidationError> {
    let has_data = wheel
        .residues
        .iter()
        .any(|residue| !residue.ignore_rmsd && residue.rmsd.is_some());
    if !has_data {
        return Err(ValidationError::new(
            "file.in.peak-list",
            "fitting needs at least one experimental peak that is not excluded",
        ));
    }

    let [tilts, rotations, orders] = grids(wheel.params());
    let mut best: Option<FitPoint> = None;
    for &tilt in &tilts {
        wheel.update_tilt(tilt)?;
        for &order in &orders {
            wheel.update_order_parameter(order)?;
            for &rotation in &rotations {
                wheel.update_rotation(rotation)?;
                let point = FitPoint {
                    tilt,
                    rotation,
                    order,
                    rmsd: wheel.rmsd,
                };
                on_point(&point);
                if best.is_none_or(|best| point.rmsd < best.rmsd) {
                    best = Some(point);
                }
            }
        }
    }

    let best = best.expect("every fit range has at least one value");
    wheel.update_tilt(best.tilt)?;
    wheel.update_order_parameter(best.order)?;
    wheel.update_rotation(best.rotation)?;
    Ok(best)
}

/// Refit copies of the wheel with Gaussian noise added to the experimental peaks.
///
/// `sigma-15n` and `sigma-dc` are the standard deviations of the noise, and
/// `random-seed` makes the result reproducible. `best` is the fit to the
/// unperturbed data. Standard deviations are those of the population of replicates.
pub fn estimate_errors(
    wheel: &Wheel,
    best: &FitPoint,
) -> Result<ErrorEstimate, ValidationError> {
    let settings = wheel.params().fit_errors();
    let noise = |key, sigma| {
        Normal::new(0.0, sigma).map_err(|e| ValidationError::new(key, e.to_string()))
    };
    let shift_noise = noise("fit.errors.sigma-15n", settings.sigma_15n)?;
    let coupling_noise = noise("fit.errors.sigma-dc", settings.sigma_dc)?;
    let mut rng = ChaCha8Rng::seed_from_u64(settings.random_seed);

    let mut replicates = Vec::with_capacity(settings.replicates);
    for _ in 0..settings.replicates {
        let mut replicate = wheel.clone();
        for (resnum, residue) in (wheel.params().resnum_start()..).zip(&wheel.residues)
        {
            if let Some(shift) = residue.exp_shift {
                let shift = shift + shift_noise.sample(&mut rng);
                replicate.update_exp_shift(resnum, Some(shift))?;
            }
            if let Some(coupling) = residue.exp_dipolar_coupling {
                let coupling = (coupling + coupling_noise.sample(&mut rng)).abs();
                replicate.update_exp_dipolar_coupling(resnum, Some(coupling))?;
            }
        }
        replicates.push(fit(&mut replicate, |_| {})?);
    }

    let tilt = statistics(replicates.iter().map(|point| point.tilt));
    let order = statistics(replicates.iter().map(|point| point.order));
    // Deviations from the best fit, within -180 to 180 degrees
    let mut rotation = statistics(replicates.iter().map(|point| {
        (point.rotation - best.rotation + 180.0).rem_euclid(360.0) - 180.0
    }));
    rotation.mean = (best.rotation + rotation.mean).rem_euclid(360.0);

    Ok(ErrorEstimate {
        replicates,
        tilt,
        rotation,
        order,
    })
}

fn statistics(values: impl ExactSizeIterator<Item = f64> + Clone) -> Statistics {
    let count = values.len() as f64;
    let mean = values.clone().sum::<f64>() / count;
    let variance = values.map(|value| (value - mean).powi(2)).sum::<f64>() / count;
    Statistics {
        mean,
        std_dev: variance.sqrt(),
    }
}

/// Values to search for tilt, rotation and order
fn grids(params: &Params) -> [Vec<f64>; 3] {
    let mut rotations = grid(params.fit_rotation(), params.rotation_deg());
    // 0 and 360 degrees are the same rotation
    if rotations.len() > 1
        && rotations[rotations.len() - 1] - rotations[0] > 360.0 - 1e-9
    {
        rotations.pop();
    }
    [
        grid(params.fit_tilt(), params.tilt_deg()),
        rotations,
        grid(params.fit_order(), params.order()),
    ]
}

/// Values from `min` to `max` in steps of `step`, or only `current` if not fitted
fn grid(range: FitRange, current: f64) -> Vec<f64> {
    if !range.enabled {
        return vec![current];
    }
    // The tolerance keeps `max` when rounding error puts it just beyond the last step
    let steps = ((range.max - range.min) / range.step + 1e-9).floor() as usize;
    (0..=steps)
        .map(|i| (range.min + i as f64 * range.step).min(range.max))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::FitErrors;
    use crate::peak_list::parse_peak_list;

    fn range(min: f64, max: f64, step: f64) -> FitRange {
        FitRange {
            enabled: true,
            min,
            max,
            step,
        }
    }

    /// Sarcolipin fit from Weber et al. (2020)
    /// https://github.com/weberdak/pisa.py/tree/master/examples/sarcolipin
    fn sln_params() -> Params {
        let mut params = Params::new();
        params.set_flip_deg(90.0).unwrap();
        params.set_resnum_range(1, 31, 6).unwrap();
        params
            .set_sequence("MGINTRELFLNFTIVLITVILMWLLVRSYQY")
            .unwrap();
        params.set_fit_tilt(range(20.0, 30.0, 0.2)).unwrap();
        params.set_fit_rotation(range(35.0, 55.0, 1.0)).unwrap();
        params.set_fit_order(range(0.8, 1.0, 0.02)).unwrap();
        params.set_resnum_exclude(vec![1, 3, 6, 7, 8, 9, 10, 11, 12, 13, 28, 29, 31]);
        params
    }

    fn sln_wheel(params: Params) -> Wheel {
        let text = include_str!("../tests/fixtures/sln.peaks.csv");
        let peaks = parse_peak_list(text, &params).unwrap();
        Wheel::from_data(params, peaks.residue_data).unwrap()
    }

    #[test]
    fn test_grid_includes_both_ends() {
        let values = grid(range(0.5, 1.0, 0.05), 0.0);
        assert_eq!(values.len(), 11);
        assert_eq!((values[0], values[10]), (0.5, 1.0));
        assert_eq!(grid(range(0.0, 10.0, 4.0), 0.0), vec![0.0, 4.0, 8.0]);
    }

    #[test]
    fn test_full_turn_is_not_searched_twice() {
        let mut params = Params::new();
        params.set_fit_rotation(range(0.0, 360.0, 4.0)).unwrap();
        assert_eq!(grid_size(&params), [1, 90, 1]);
    }

    #[test]
    fn test_fit_recovers_published_sln_values() {
        let mut wheel = sln_wheel(sln_params());
        let mut lowest = f64::MAX;
        let mut count = 0;
        let best = fit(&mut wheel, |point| {
            count += 1;
            lowest = lowest.min(point.rmsd);
        })
        .unwrap();

        assert_eq!(count, 51 * 21 * 11);
        assert_eq!(best.rmsd, lowest);
        assert!((best.tilt - 24.6).abs() < 0.5, "tilt {}", best.tilt);
        assert!(
            (best.rotation - 46.0).abs() < 2.0,
            "rotation {}",
            best.rotation
        );
        assert!((best.order - 0.9).abs() < 0.03, "order {}", best.order);
        assert_eq!(wheel.params().tilt_deg(), best.tilt);
        assert_eq!(wheel.params().rotation_deg(), best.rotation);
        assert_eq!(wheel.params().order(), best.order);
        assert_eq!(wheel.rmsd, best.rmsd);
    }

    #[test]
    fn test_fit_without_included_data_is_rejected() {
        let mut wheel = Wheel::new(Params::new());
        assert!(fit(&mut wheel, |_| {}).is_err());
    }

    #[test]
    fn test_errors_are_reproducible_and_depend_on_seed() {
        let estimate = |random_seed, sigma: f64| {
            let mut params = sln_params();
            params.set_fit_tilt(range(20.0, 30.0, 1.0)).unwrap();
            params.set_fit_order(range(0.8, 1.0, 0.1)).unwrap();
            params
                .set_fit_errors(FitErrors {
                    enabled: true,
                    replicates: 5,
                    random_seed,
                    sigma_15n: sigma,
                    sigma_dc: sigma / 4.0,
                })
                .unwrap();
            let mut wheel = sln_wheel(params);
            let best = fit(&mut wheel, |_| {}).unwrap();
            (best, estimate_errors(&wheel, &best).unwrap())
        };

        let (_, first) = estimate(42, 1.6);
        assert_eq!(first, estimate(42, 1.6).1);
        assert_ne!(first.replicates, estimate(7, 1.6).1.replicates);
        assert_eq!(first.replicates.len(), 5);

        let (best, noiseless) = estimate(42, 0.0);
        assert!(noiseless.replicates.iter().all(|point| *point == best));
        assert_eq!(noiseless.tilt.std_dev, 0.0);
        assert!((noiseless.rotation.mean - best.rotation).abs() < 1e-9);
    }
}
