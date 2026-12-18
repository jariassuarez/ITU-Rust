//! Regression tests against reference outputs generated directly with ITU-Rpy.

use itu_rust::{AtmosphereInput, atmospheric_attenuation_slant_path};
use serde::Deserialize;

#[derive(Deserialize)]
struct Fixture {
    samples: Vec<Sample>,
}

#[derive(Deserialize)]
struct Sample {
    inputs: Inputs,
    outputs: Outputs,
}

#[derive(Deserialize)]
struct Inputs {
    latitude_deg: f64,
    longitude_deg: f64,
    frequency_ghz: f64,
    elevation_deg: f64,
    unavailability_percent: f64,
    antenna_diameter_m: f64,
}

#[derive(Deserialize)]
#[allow(clippy::struct_field_names)]
struct Outputs {
    gaseous_db: f64,
    cloud_db: f64,
    rain_db: f64,
    scintillation_db: f64,
    total_db: f64,
}

#[test]
fn matches_itur_reference_samples() -> Result<(), Box<dyn std::error::Error>> {
    let fixture: Fixture = serde_json::from_str(include_str!("fixtures/itur_reference.json"))?;
    let mut worst_total = 0.0_f64;
    let mut worst_component = 0.0_f64;
    let mut worst_case = String::new();
    for (index, sample) in fixture.samples.iter().enumerate() {
        let input = AtmosphereInput::new(
            sample.inputs.latitude_deg,
            sample.inputs.longitude_deg,
            sample.inputs.frequency_ghz,
            sample.inputs.elevation_deg,
            sample.inputs.unavailability_percent,
            sample.inputs.antenna_diameter_m,
        );
        let loss = atmospheric_attenuation_slant_path(&input)?;
        let diffs = [
            (
                "gaseous",
                (loss.gaseous_db - sample.outputs.gaseous_db).abs(),
            ),
            ("cloud", (loss.cloud_db - sample.outputs.cloud_db).abs()),
            ("rain", (loss.rain_db - sample.outputs.rain_db).abs()),
            (
                "scint",
                (loss.scintillation_db - sample.outputs.scintillation_db).abs(),
            ),
            ("total", (loss.total_db - sample.outputs.total_db).abs()),
        ];
        for (name, diff) in diffs {
            if name == "total" {
                if diff > worst_total {
                    worst_total = diff;
                    worst_case = format!(
                        "#{index} {name} got {:.5} expected {:.5} lat={} lon={} f={} el={}",
                        loss.total_db,
                        sample.outputs.total_db,
                        sample.inputs.latitude_deg,
                        sample.inputs.longitude_deg,
                        sample.inputs.frequency_ghz,
                        sample.inputs.elevation_deg
                    );
                }
            } else if diff > worst_component {
                worst_component = diff;
            }
            assert!(
                diff <= 0.02,
                "sample #{index} component {name} differs by {diff:.5} dB: got {loss:?}, expected {:.5}/{:.5}/{:.5}/{:.5}/{:.5}",
                sample.outputs.gaseous_db,
                sample.outputs.cloud_db,
                sample.outputs.rain_db,
                sample.outputs.scintillation_db,
                sample.outputs.total_db
            );
        }
    }
    println!(
        "worst total diff {worst_total:.5} dB; worst component {worst_component:.5} dB; {worst_case}"
    );
    Ok(())
}
