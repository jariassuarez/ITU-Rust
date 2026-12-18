//! High-level ITU-R P.618-13 slant-path atmospheric attenuation service.

use crate::cloud::cloud_attenuation_db;
use crate::gas::gaseous_attenuation_slant_path_db;
use crate::maps::{surface_mean_temperature_k, topographic_altitude_km, water_vapour_p1};
use crate::rain::rain_attenuation_db;
use crate::scintillation::scintillation_attenuation_db;
use crate::{Error, Result};

/// Inputs for the ITU-R atmospheric attenuation prediction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtmosphereInput {
    /// Ground-station geodetic latitude (degrees, -90..90).
    pub latitude_deg: f64,
    /// Ground-station longitude (degrees, -180..180).
    pub longitude_deg: f64,
    /// Carrier frequency (GHz, 0..1000).
    pub frequency_ghz: f64,
    /// Elevation angle (degrees, 0..90).
    pub elevation_deg: f64,
    /// Percentage of time (%): must be in `(0, 1]`.
    pub unavailability_percent: f64,
    /// Ground-station antenna diameter (metres, 0..100).
    pub antenna_diameter_m: f64,
}

impl AtmosphereInput {
    /// Create an input with the standard 0.5 antenna efficiency used by P.618.
    #[must_use]
    pub const fn new(
        latitude_deg: f64,
        longitude_deg: f64,
        frequency_ghz: f64,
        elevation_deg: f64,
        unavailability_percent: f64,
        antenna_diameter_m: f64,
    ) -> Self {
        Self {
            latitude_deg,
            longitude_deg,
            frequency_ghz,
            elevation_deg,
            unavailability_percent,
            antenna_diameter_m,
        }
    }
}

/// Component and total atmospheric attenuation (dB).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtmosphericLoss {
    /// Gaseous attenuation including water vapour (dB).
    pub gaseous_db: f64,
    /// Cloud attenuation (dB).
    pub cloud_db: f64,
    /// Rain attenuation (dB).
    pub rain_db: f64,
    /// Tropospheric scintillation fade depth (dB).
    pub scintillation_db: f64,
    /// Total atmospheric attenuation (dB).
    pub total_db: f64,
}

/// P.835-6 standard atmosphere pressure (hPa) at geometric height `h_km`.
#[must_use]
pub fn standard_pressure_hpa(h_km: f64) -> f64 {
    let h_p = 6356.766 * h_km / (6356.766 + h_km);
    if h_p <= 11.0 {
        1013.25 * (288.15 / (288.15 - 6.5 * h_p)).powf(-34.1632 / 6.5)
    } else if h_p <= 20.0 {
        226.3226 * (-34.1632 * (h_p - 11.0) / 216.65).exp()
    } else if h_p <= 32.0 {
        54.74980 * (216.65 / (216.65 + (h_p - 20.0))).powf(34.1632)
    } else if h_p <= 47.0 {
        8.680422 * (228.65 / (228.65 + 2.8 * (h_p - 32.0))).powf(34.1632 / 2.8)
    } else if h_p <= 51.0 {
        1.109106 * (-34.1632 * (h_p - 47.0) / 270.65).exp()
    } else if h_p <= 71.0 {
        0.6694167 * (270.65 / (270.65 - 2.8 * (h_p - 51.0))).powf(-34.1632 / 2.8)
    } else if h_p <= 84.852 {
        0.03956649 * (214.65 / (214.65 - 2.0 * (h_p - 71.0))).powf(-34.1632 / 2.0)
    } else if (86.0..=100.0).contains(&h_km) {
        (95.571899 - 4.011801 * h_km + 6.424731e-2 * h_km.powi(2) - 4.789660e-4 * h_km.powi(3)
            + 1.340543e-6 * h_km.powi(4))
        .exp()
    } else {
        1e-62
    }
}

fn validate(input: &AtmosphereInput) -> Result<()> {
    if !input.latitude_deg.is_finite() || !(-90.0..=90.0).contains(&input.latitude_deg) {
        return Err(Error::InvalidInput("latitude_deg must be in [-90, 90]"));
    }
    if !input.longitude_deg.is_finite() || !(-180.0..=180.0).contains(&input.longitude_deg) {
        return Err(Error::InvalidInput("longitude_deg must be in [-180, 180]"));
    }
    if !input.frequency_ghz.is_finite()
        || !(0.0..=1000.0).contains(&input.frequency_ghz)
        || input.frequency_ghz == 0.0
    {
        return Err(Error::InvalidInput(
            "frequency_ghz must be finite and in (0, 1000]",
        ));
    }
    if !input.elevation_deg.is_finite()
        || !(0.0..=90.0).contains(&input.elevation_deg)
        || input.elevation_deg == 0.0
    {
        return Err(Error::InvalidInput(
            "elevation_deg must be finite and in (0, 90]",
        ));
    }
    if !input.unavailability_percent.is_finite()
        || !(0.001..=1.0).contains(&input.unavailability_percent)
    {
        return Err(Error::InvalidInput(
            "unavailability_percent must be finite and in [0.001, 1]",
        ));
    }
    if !input.antenna_diameter_m.is_finite() || !(0.0..=100.0).contains(&input.antenna_diameter_m) {
        return Err(Error::InvalidInput(
            "antenna_diameter_m must be finite and in [0, 100]",
        ));
    }
    Ok(())
}

/// Compute ITU-R P.618-13 atmospheric attenuation components and total (dB).
pub fn atmospheric_attenuation_slant_path(input: &AtmosphereInput) -> Result<AtmosphericLoss> {
    validate(input)?;
    let lat = input.latitude_deg;
    let lon = input.longitude_deg;
    let f = input.frequency_ghz;
    let el = input.elevation_deg;
    let p = input.unavailability_percent;

    let hs = topographic_altitude_km(lat, lon).map_err(Error::Map)?;
    let temperature_k = surface_mean_temperature_k(lat, lon).map_err(Error::Map)?;
    let pressure_hpa = standard_pressure_hpa(hs);
    let v_t = water_vapour_p1(lat, lon, hs, true).map_err(Error::Map)?;
    let rho = water_vapour_p1(lat, lon, hs, false).map_err(Error::Map)?;

    let rain_db = rain_attenuation_db(lat, lon, f, el, hs, p, None)?;
    let gaseous_db = gaseous_attenuation_slant_path_db(
        f,
        el,
        rho,
        pressure_hpa,
        temperature_k,
        Some(v_t),
        Some(hs),
    )?;
    let cloud_db = cloud_attenuation_db(lat, lon, el, f, None)?;
    let scintillation_db =
        scintillation_attenuation_db(lat, lon, f, el, p, input.antenna_diameter_m, 0.5, 1000.0)?;
    let total_db = gaseous_db + ((rain_db + cloud_db).powi(2) + scintillation_db.powi(2)).sqrt();

    Ok(AtmosphericLoss {
        gaseous_db,
        cloud_db,
        rain_db,
        scintillation_db,
        total_db,
    })
}

/// Convenience wrapper returning only the total atmospheric attenuation (dB).
pub fn atmospheric_attenuation_db(input: &AtmosphereInput) -> Result<f64> {
    Ok(atmospheric_attenuation_slant_path(input)?.total_db)
}
