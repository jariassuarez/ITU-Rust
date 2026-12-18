//! ITU-R P.840-7 cloud attenuation.

use crate::maps::reduced_liquid_water_p1;
use crate::{Error, Result};

/// P.840 cloud specific attenuation coefficient (dB/km)/(g/m3) at 0 deg C.
pub fn cloud_specific_attenuation(frequency_ghz: f64) -> f64 {
    let t_kelvin = 273.15;
    let theta: f64 = 300.0 / t_kelvin;
    let epsilon0 = 77.66 + 103.3 * (theta - 1.0);
    let epsilon1 = 0.0671 * epsilon0;
    let epsilon2 = 3.52;
    let fp = 20.20 - 146.0 * (theta - 1.0) + 316.0 * (theta - 1.0).powi(2);
    let fs = 39.8 * fp;
    let epsilonp = (epsilon0 - epsilon1) / (1.0 + (frequency_ghz / fp).powi(2))
        + (epsilon1 - epsilon2) / (1.0 + (frequency_ghz / fs).powi(2))
        + epsilon2;
    let epsilonpp = frequency_ghz * (epsilon0 - epsilon1)
        / (fp * (1.0 + (frequency_ghz / fp).powi(2)))
        + frequency_ghz * (epsilon1 - epsilon2) / (fs * (1.0 + (frequency_ghz / fs).powi(2)));
    let eta = (2.0 + epsilonp) / epsilonpp;
    (0.819 * frequency_ghz) / (epsilonpp * (1.0 + eta * eta))
}

/// P.840-7 cloud attenuation (dB) on a slant path.
pub fn cloud_attenuation_db(
    latitude_deg: f64,
    longitude_deg: f64,
    elevation_deg: f64,
    frequency_ghz: f64,
    lred_override: Option<f64>,
) -> Result<f64> {
    if !(0.0..=1000.0).contains(&frequency_ghz) {
        return Err(Error::InvalidInput(
            "frequency_ghz for cloud attenuation must be in [0, 1000]",
        ));
    }
    let lred = match lred_override {
        Some(value) => value,
        None => reduced_liquid_water_p1(latitude_deg, longitude_deg).map_err(Error::Map)?,
    };
    let kl = cloud_specific_attenuation(frequency_ghz);
    let attenuation = lred * kl / elevation_deg.to_radians().sin();
    Ok(attenuation.max(0.0))
}
