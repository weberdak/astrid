use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

/// An empty directory that is removed when dropped
struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir()
            .join(format!("astrid-cli-{name}-{}", std::process::id()));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn astrid(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_astrid"))
        .args(args)
        .output()
        .unwrap()
}

const CONFIG: &str = r#"
[file.in]
peak-list = "peaks.csv"

[sample]
flip = 90.0
resnum-end = 31
resnum-ref = 6
sequence = "MGINTRELFLNFTIVLITVILMWLLVRSYQY"

[fit]
fit-tilt = true
fit-tilt-range = [20.0, 30.0]
fit-rotation = true
fit-rotation-range = [35.0, 55.0]
fit-rotation-step = 1.0
fit-order = true
fit-order-range = [0.8, 1.0]
resnum-exclude = [1, 3, 6, 7, 8, 9, 10, 11, 12, 13, 28, 29, 31]

[fit.errors]
fit-errors = true
replicates = 3
"#;

#[test]
fn test_help() {
    let output = astrid(&["--help"]);
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    assert!(text.contains("--verbose"));
}

#[test]
fn test_fit_writes_outputs_next_to_the_config() {
    let dir = TempDir::new("fit");
    let peaks = include_str!("fixtures/sln.peaks.csv");
    dir.write("peaks.csv", &peaks.replacen("1.348", "-1.348", 1));
    dir.write("run.toml", CONFIG);
    let config = dir.0.join("run.toml");
    let config = config.to_str().unwrap();

    let quiet = astrid(&[config]);
    assert!(quiet.status.success(), "{quiet:?}");
    assert!(quiet.stdout.is_empty());
    assert!(String::from_utf8_lossy(&quiet.stderr).contains("negative dipolar"));

    let log = dir.read("astrid.log");
    for expected in ["negative dipolar", "Best fit", "Replicate 3", "Fit errors"] {
        assert!(log.contains(expected), "log is missing '{expected}'");
    }
    assert_eq!(dir.read("residues.csv").lines().count(), 32);
    assert_eq!(dir.read("fit.csv").lines().count(), 1 + 11 * 21 * 5);
    assert_eq!(dir.read("wave.csv").lines().count(), 1 + 15);

    let verbose = astrid(&[config, "--verbose"]);
    assert!(verbose.status.success());
    // Warnings go to stderr, and everything else to stdout
    let log_without_warnings: String = dir
        .read("astrid.log")
        .split_inclusive('\n')
        .filter(|line| !line.starts_with("Warning:"))
        .collect();
    assert_eq!(
        String::from_utf8_lossy(&verbose.stdout),
        log_without_warnings
    );

    let disabled = astrid(&[config, "--verbose", "false"]);
    assert!(disabled.status.success());
    assert!(disabled.stdout.is_empty());
}

#[test]
fn test_label_not_matching_sequence_fails() {
    let dir = TempDir::new("mismatch");
    dir.write("peaks.csv", "L3,135.499,1.348\n");
    dir.write("run.toml", CONFIG);

    let output = astrid(&[dir.0.join("run.toml").to_str().unwrap()]);
    assert!(!output.status.success());
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(error.contains("does not match the sequence"), "{error}");
    assert!(
        dir.read("astrid.log")
            .contains("does not match the sequence")
    );
    assert!(!dir.0.join("residues.csv").exists());
}
