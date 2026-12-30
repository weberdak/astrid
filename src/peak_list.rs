//! Reading and validating experimental peak lists.
//!
//! A peak list is a CSV file without a header. Each line holds a residue (one-letter
//! amino acid code and residue number, such as `I3`), its 15N chemical shift in ppm
//! and its 15N-1H dipolar coupling in kHz. One of the two values may be left empty.

use crate::params::{AMINO_ACIDS, Params, ValidationError};
use crate::residue::ResidueData;

/// Experimental data for every simulated residue
pub struct PeakList {
    /// One entry per simulated residue, in order, including those without peaks
    pub residue_data: Vec<ResidueData>,
    /// Problems that were corrected or could not be checked
    pub warnings: Vec<String>,
}

/// Parse a peak list and check it against the residues defined in the parameters.
/// An empty peak list gives residues without experimental data.
pub fn parse_peak_list(
    text: &str,
    params: &Params,
) -> Result<PeakList, ValidationError> {
    let start = params.resnum_start();
    let reference = params.resnum_ref() as isize;
    let sequence = params.sequence().as_bytes();

    let mut residue_data: Vec<ResidueData> = (start..=params.resnum_end())
        .map(|resnum| {
            ResidueData::new(
                resnum as isize - reference,
                sequence.get(resnum - start).map(|&code| [code]),
                None,
                None,
                false,
            )
        })
        .collect();
    let mut warnings = Vec::new();
    let mut has_peaks = false;

    let lines = text.trim_start_matches('\u{feff}').lines();
    for (number, line) in (1..).zip(lines) {
        if line.trim().is_empty() {
            continue;
        }
        let invalid = |message: String| {
            ValidationError::new(
                "file.in.peak-list",
                format!("line {number}: {message}"),
            )
        };

        let fields: Vec<&str> = line.split(',').map(str::trim).collect();
        let &[residue, shift, coupling] = fields.as_slice() else {
            return Err(invalid(format!(
                "expected residue,shift,coupling but found '{line}'"
            )));
        };

        let (code, resnum) = parse_residue(residue).ok_or_else(|| {
            invalid(format!(
                "'{residue}' is not a one-letter amino acid code followed by a \
                 residue number"
            ))
        })?;
        params
            .validate_resnum(resnum)
            .map_err(|e| invalid(e.message))?;
        let position = resnum - start;

        if let Some(&expected) = sequence.get(position)
            && expected != code
        {
            return Err(invalid(format!(
                "'{residue}' does not match the sequence, which has {}{resnum}",
                expected as char
            )));
        }

        let value = |field: &str| -> Result<Option<f64>, ValidationError> {
            if field.is_empty() {
                return Ok(None);
            }
            field
                .parse()
                .ok()
                .filter(|value: &f64| value.is_finite())
                .map(Some)
                .ok_or_else(|| invalid(format!("'{field}' is not a finite number")))
        };
        let shift = value(shift)?;
        let mut coupling = value(coupling)?;
        if shift.is_none() && coupling.is_none() {
            return Err(invalid(format!("'{residue}' has no peak values")));
        }
        if let Some(negative) = coupling.filter(|&value| value < 0.0) {
            warnings.push(format!(
                "peak list line {number}: converted the negative dipolar coupling of \
                 {residue} ({negative}) to positive"
            ));
            coupling = Some(-negative);
        }

        let data = &mut residue_data[position];
        if data.exp_shift.is_some() || data.exp_dipolar_coupling.is_some() {
            return Err(invalid(format!(
                "residue {resnum} is listed more than once"
            )));
        }
        data.label = Some([code]);
        data.exp_shift = shift;
        data.exp_dipolar_coupling = coupling;
        has_peaks = true;
    }

    for &resnum in params.resnum_exclude() {
        params
            .validate_resnum(resnum)
            .map_err(|e| ValidationError::new("fit.resnum-exclude", e.message))?;
        residue_data[resnum - start].ignore_rmsd = true;
    }

    if has_peaks && sequence.is_empty() {
        warnings.push(
            "sample.sequence is empty, so peak list residue codes were not checked"
                .to_string(),
        );
    }

    Ok(PeakList {
        residue_data,
        warnings,
    })
}

/// Split a label such as `I3` into its amino acid code and residue number
fn parse_residue(label: &str) -> Option<(u8, usize)> {
    let mut chars = label.chars();
    let code = chars.next().filter(|&c| AMINO_ACIDS.contains(c))?;
    let number = chars.as_str();
    if !number.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    Some((code as u8, number.parse().ok()?))
}

#[cfg(test)]
mod tests {
    use super::*;

    const SLN_PEAKS: &str = include_str!("../tests/fixtures/sln.peaks.csv");

    fn sln_params() -> Params {
        let mut params = Params::new();
        params.set_resnum_range(1, 31, 6).unwrap();
        params
            .set_sequence("MGINTRELFLNFTIVLITVILMWLLVRSYQY")
            .unwrap();
        params
    }

    #[test]
    fn test_sln_fixture_is_accepted_without_warnings() {
        let mut params = sln_params();
        params.set_resnum_exclude(vec![3]);
        let peaks = parse_peak_list(SLN_PEAKS, &params).unwrap();
        assert!(peaks.warnings.is_empty());
        assert_eq!(peaks.residue_data.len(), 31);

        let i3 = &peaks.residue_data[2];
        assert_eq!((i3.index, i3.label), (-3, Some(*b"I")));
        assert_eq!(i3.exp_shift, Some(135.499));
        assert_eq!(i3.exp_dipolar_coupling, Some(1.348));
        assert!(i3.ignore_rmsd);

        let m1 = &peaks.residue_data[0];
        assert_eq!((m1.label, m1.exp_shift), (Some(*b"M"), None));
        assert!(!m1.ignore_rmsd);
    }

    #[test]
    fn test_negative_coupling_is_made_positive_with_warning() {
        let peaks = parse_peak_list("I3,135.499,-1.348\r\n", &sln_params()).unwrap();
        assert_eq!(peaks.residue_data[2].exp_dipolar_coupling, Some(1.348));
        assert_eq!(peaks.warnings.len(), 1);
        assert!(peaks.warnings[0].contains("I3"));
    }

    #[test]
    fn test_one_value_may_be_missing() {
        let peaks = parse_peak_list("I3,135.499,\nL8,,1.011", &sln_params()).unwrap();
        assert_eq!(peaks.residue_data[2].exp_dipolar_coupling, None);
        assert_eq!(peaks.residue_data[7].exp_shift, None);
    }

    #[test]
    fn test_invalid_lines_are_rejected() {
        for text in [
            "Residue,Shift,Coupling",
            "L3,135.499,1.348",
            "3,135.499,1.348",
            "I,135.499,1.348",
            "ILE3,135.499,1.348",
            "I+3,135.499,1.348",
            "B3,135.499,1.348",
            "Y32,135.499,1.348",
            "I3,135.499",
            "I3,135.499,1.348,0",
            "I3,abc,1.348",
            "I3,NaN,1.348",
            "I3,,",
            "I3,135.499,1.348\nI3,135.499,1.348",
        ] {
            let error = parse_peak_list(text, &sln_params()).err().expect(text);
            assert_eq!(error.parameter, "file.in.peak-list", "{text}");
        }
    }

    #[test]
    fn test_excluded_residue_outside_range_is_rejected() {
        let mut params = sln_params();
        params.set_resnum_exclude(vec![32]);
        let error = parse_peak_list("", &params).err().unwrap();
        assert_eq!(error.parameter, "fit.resnum-exclude");
    }
}
