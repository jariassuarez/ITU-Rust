//! ITU-R P.618-13 tropospheric scintillation attenuation.

use crate::maps::wet_term_refractivity_p50;
use crate::{Error, Result};

/// P.618-13 scintillation fade depth (dB) exceeded for `unavailability_percent`.
#[allow(clippy::too_many_arguments)]
pub fn scintillation_attenuation_db(
    latitude_deg: f64,
    longitude_deg: f64,
    frequency_ghz: f64,
    elevation_deg: f64,
    unavailability_percent: f64,
    antenna_diameter_m: f64,
    antenna_efficiency: f64,
    turbulent_layer_height_m: f64,
) -> Result<f64> {
    if !(0.01..=50.0).contains(&unavailability_percent) {
        return Err(Error::InvalidInput(
            "unavailability_percent for scintillation must be in [0.01, 50]",
        ));
    }
    let n_wet = wet_term_refractivity_p50(latitude_deg, longitude_deg).map_err(Error::Map)?;
    let sigma_ref = 3.6e-3 + 1.0e-4 * n_wet;
    let el_rad = elevation_deg.to_radians();
    let sin_el = el_rad.sin();
    let path_length = 2.0 * turbulent_layer_height_m / ((sin_el.powi(2) + 2.35e-4).sqrt() + sin_el);
    let d_eff = antenna_efficiency.sqrt() * antenna_diameter_m;
    let x = 1.22 * d_eff.powi(2) * frequency_ghz / path_length;
    let g = if x >= 7.0 {
        0.0
    } else {
        let argument =
            3.86 * (x.powi(2) + 1.0).powf(11.0 / 12.0) * (11.0 / 6.0 * f64::atan2(1.0, x)).sin()
                - 7.08 * x.powf(5.0 / 6.0);
        argument.max(0.0).sqrt()
    };
    let sigma = sigma_ref * frequency_ghz.powf(7.0 / 12.0) * g / sin_el.powf(1.2);
    let log_p = unavailability_percent.log10();
    let a = -0.061 * log_p.powi(3) + 0.072 * log_p.powi(2) - 1.71 * log_p + 3.0;
    Ok(a * sigma)
}
