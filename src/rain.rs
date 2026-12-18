//! ITU-R P.838-3 rain specific attenuation and P.618-13 rain attenuation.

use crate::maps::{rain_height_km, rainfall_rate_r001};
use crate::{Error, Result};

const EPSILON: f64 = 1e-9;

fn curve(frequency_ghz: f64, a: f64, b: f64, c: f64) -> f64 {
    a * (-((frequency_ghz.log10() - b) / c).powi(2)).exp()
}

/// P.838-3 specific attenuation coefficients `(k, alpha)` for rain.
pub fn rain_specific_attenuation_coefficients(
    frequency_ghz: f64,
    elevation_deg: f64,
    tau_deg: f64,
) -> (f64, f64) {
    let kh = [
        (-5.33980, -0.10008, 1.13098),
        (-0.35351, 1.2697, 0.454),
        (-0.23789, 0.86036, 0.15354),
        (-0.94158, 0.64552, 0.16817),
    ];
    let kv = [
        (-3.80595, 0.56934, 0.81061),
        (-3.44965, -0.22911, 0.51059),
        (-0.39902, 0.73042, 0.11899),
        (0.50167, 1.07319, 0.27195),
    ];
    let alphah = [
        (-0.14318, 1.82442, -0.55187),
        (0.29591, 0.77564, 0.19822),
        (0.32177, 0.63773, 0.13164),
        (-5.37610, -0.96230, 1.47828),
        (16.1721, -3.29980, 3.4399),
    ];
    let alphav = [
        (-0.07771, 2.3384, -0.76284),
        (0.56727, 0.95545, 0.54039),
        (-0.20238, 1.1452, 0.26809),
        (-48.2991, 0.791669, 0.116226),
        (48.5833, 0.791459, 0.116479),
    ];

    let k_h_db: f64 = kh
        .into_iter()
        .map(|(a, b, c)| curve(frequency_ghz, a, b, c))
        .sum::<f64>()
        + (-0.18961) * frequency_ghz.log10()
        + 0.71147;
    let k_v_db: f64 = kv
        .into_iter()
        .map(|(a, b, c)| curve(frequency_ghz, a, b, c))
        .sum::<f64>()
        + (-0.16398) * frequency_ghz.log10()
        + 0.63297;
    let kh = 10_f64.powf(k_h_db);
    let kv = 10_f64.powf(k_v_db);

    let alpha_h: f64 = alphah
        .into_iter()
        .map(|(a, b, c)| curve(frequency_ghz, a, b, c))
        .sum::<f64>()
        + 0.67849 * frequency_ghz.log10()
        - 1.95537;
    let alpha_v: f64 = alphav
        .into_iter()
        .map(|(a, b, c)| curve(frequency_ghz, a, b, c))
        .sum::<f64>()
        + (-0.053739) * frequency_ghz.log10()
        + 0.83433;

    let el = elevation_deg.to_radians();
    let cos_term = el.cos().powi(2) * (2.0 * tau_deg.to_radians()).cos();
    let k = (kh + kv + (kh - kv) * cos_term) / 2.0;
    let alpha =
        (kh * alpha_h + kv * alpha_v + (kh * alpha_h - kv * alpha_v) * cos_term) / (2.0 * k);
    (k, alpha)
}

/// P.618-13 rain attenuation (dB) exceeded for `unavailability_percent`.
pub fn rain_attenuation_db(
    latitude_deg: f64,
    longitude_deg: f64,
    frequency_ghz: f64,
    elevation_deg: f64,
    site_altitude_km: f64,
    unavailability_percent: f64,
    r001_override: Option<f64>,
) -> Result<f64> {
    if !(0.001..=5.0).contains(&unavailability_percent) {
        return Err(Error::InvalidInput(
            "unavailability_percent for rain attenuation must be in [0.001, 5]",
        ));
    }
    let p = unavailability_percent;
    let re = 8500.0;
    let hr = rain_height_km(latitude_deg, longitude_deg).map_err(Error::Map)?;
    let el_rad = elevation_deg.to_radians();
    let sin_el = el_rad.sin();

    let ls = if elevation_deg >= 5.0 {
        (hr - site_altitude_km) / sin_el
    } else {
        2.0 * (hr - site_altitude_km)
            / ((sin_el.powi(2) + 2.0 * (hr - site_altitude_km) / re).sqrt() + sin_el)
    };
    let lg = (ls * el_rad.cos()).abs();

    let r001 = match r001_override {
        Some(value) => value + EPSILON,
        None => rainfall_rate_r001(latitude_deg, longitude_deg).map_err(Error::Map)? + EPSILON,
    };
    let (k, alpha) = rain_specific_attenuation_coefficients(frequency_ghz, elevation_deg, 45.0);
    let gammar = k * r001.powf(alpha);

    let r001_factor = 1.0
        / (1.0 + 0.78 * (lg * gammar / frequency_ghz).sqrt() - 0.38 * (1.0 - (-2.0 * lg).exp()));
    let eta = (hr - site_altitude_km).atan2(lg * r001_factor).to_degrees();
    let delta_h = if hr - site_altitude_km <= 0.0 {
        EPSILON
    } else {
        hr - site_altitude_km
    };
    let lr = if eta > elevation_deg {
        lg * r001_factor / el_rad.cos()
    } else {
        delta_h / sin_el
    };
    let xi = if latitude_deg.abs() < 36.0 {
        36.0 - latitude_deg.abs()
    } else {
        0.0
    };
    let v001 = 1.0
        / (1.0
            + sin_el.sqrt()
                * (31.0 * (1.0 - (-(elevation_deg / (1.0 + xi))).exp()) * (lr * gammar).sqrt()
                    / frequency_ghz.powi(2)
                    - 0.45));
    let le = lr * v001;
    let a001 = gammar * le;

    let beta = if p >= 1.0 {
        0.0
    } else if latitude_deg.abs() >= 36.0 {
        0.0
    } else if latitude_deg.abs() < 36.0 && elevation_deg > 25.0 {
        -0.005 * (latitude_deg.abs() - 36.0)
    } else {
        -0.005 * (latitude_deg.abs() - 36.0) + 1.8 - 4.25 * sin_el
    };

    let exponent = -(0.655 + 0.033 * p.ln() - 0.045 * a001.ln() - beta * (1.0 - p) * sin_el);
    Ok(a001 * (p / 0.01).powf(exponent))
}
