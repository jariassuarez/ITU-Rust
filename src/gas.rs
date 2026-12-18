//! ITU-R P.676-12 gaseous attenuation (Annex 2 approximation with exact
//! line-by-line specific attenuation and equivalent heights).

use std::sync::OnceLock;

use crate::{Error, Result};

const OXYGEN_LINES: &str = include_str!("../data/v12_lines_oxygen.txt");
const WATER_LINES: &str = include_str!("../data/v12_lines_water_vapour.txt");

static LINE_TABLES: OnceLock<std::result::Result<(Vec<[f64; 7]>, Vec<[f64; 7]>), String>> =
    OnceLock::new();

fn parse_table(text: &str) -> std::result::Result<Vec<[f64; 7]>, String> {
    let mut rows = Vec::new();
    for (line_index, line) in text.lines().enumerate() {
        if line_index == 0 || line.trim().is_empty() {
            continue;
        }
        let mut values = [0.0_f64; 7];
        let mut count = 0;
        for field in line.split(',') {
            if count >= 7 {
                break;
            }
            values[count] = field
                .trim()
                .parse::<f64>()
                .map_err(|e| format!("invalid line table field: {e}"))?;
            count += 1;
        }
        if count != 7 {
            return Err(format!("expected 7 columns in line table, got {count}"));
        }
        rows.push(values);
    }
    Ok(rows)
}

fn tables() -> Result<&'static (Vec<[f64; 7]>, Vec<[f64; 7]>)> {
    let result = LINE_TABLES.get_or_init(|| {
        let oxygen = parse_table(OXYGEN_LINES)?;
        let water = parse_table(WATER_LINES)?;
        Ok((oxygen, water))
    });
    match result {
        Ok(value) => Ok(value),
        Err(message) => Err(Error::LineTable(message.clone())),
    }
}

fn water_vapour_pressure(rho: f64, temperature_k: f64) -> f64 {
    rho * temperature_k / 216.7
}

/// Line-by-line dry-air specific attenuation (dB/km), P.676-12.
pub fn gamma0_exact(
    frequency_ghz: f64,
    pressure_hpa: f64,
    rho: f64,
    temperature_k: f64,
) -> Result<f64> {
    let (oxygen, _) = tables()?;
    let theta = 300.0 / temperature_k;
    let e = water_vapour_pressure(rho, temperature_k);
    let mut npp = 0.0;
    for line in oxygen {
        let f0 = line[0];
        let a1 = line[1];
        let a2 = line[2];
        let a3 = line[3];
        let a4 = line[4];
        let a5 = line[5];
        let a6 = line[6];
        let mut df = a3 * 1.0e-4 * (pressure_hpa * theta.powf(0.8 - a4) + 1.1 * e * theta);
        df = (df * df + 2.25e-6).sqrt();
        let delta = (a5 + a6 * theta) * 1.0e-4 * (pressure_hpa + e) * theta.powf(0.8);
        let fi = frequency_ghz / f0
            * ((df - delta * (f0 - frequency_ghz)) / ((f0 - frequency_ghz).powi(2) + df * df)
                + (df - delta * (f0 + frequency_ghz)) / ((f0 + frequency_ghz).powi(2) + df * df));
        let si = a1 * 1.0e-7 * pressure_hpa * theta.powi(3) * (a2 * (1.0 - theta)).exp();
        npp += si * fi;
    }
    let d = 5.6e-4 * (pressure_hpa + e) * theta.powf(0.8);
    let nd = frequency_ghz
        * pressure_hpa
        * theta.powi(2)
        * (6.14e-5 / (d * (1.0 + (frequency_ghz / d).powi(2)))
            + 1.4e-12 * pressure_hpa * theta.powf(1.5) / (1.0 + 1.9e-5 * frequency_ghz.powf(1.5)));
    Ok(0.1820 * frequency_ghz * (npp + nd))
}

/// Line-by-line water-vapour specific attenuation (dB/km), P.676-12.
pub fn gammaw_exact(
    frequency_ghz: f64,
    pressure_hpa: f64,
    rho: f64,
    temperature_k: f64,
) -> Result<f64> {
    let (_, water) = tables()?;
    let theta = 300.0 / temperature_k;
    let e = water_vapour_pressure(rho, temperature_k);
    let mut npp = 0.0;
    for line in water {
        let f0 = line[0];
        let b1 = line[1];
        let b2 = line[2];
        let b3 = line[3];
        let b4 = line[4];
        let b5 = line[5];
        let b6 = line[6];
        let raw = b3 * 1.0e-4 * (pressure_hpa * theta.powf(b4) + b5 * e * theta.powf(b6));
        let df = 0.535 * raw + (0.217 * raw * raw + 2.1316e-12 * f0 * f0 / theta).sqrt();
        let fi = frequency_ghz / f0
            * (df / ((f0 - frequency_ghz).powi(2) + df * df)
                + df / ((f0 + frequency_ghz).powi(2) + df * df));
        let si = b1 * 1.0e-1 * e * theta.powf(3.5) * (b2 * (1.0 - theta)).exp();
        npp += si * fi;
    }
    Ok(0.1820 * frequency_ghz * npp)
}

const T2_COEFFS: [(f64, f64); 7] = [
    (0.1597, 118.750334),
    (0.1066, 368.498246),
    (0.1325, 424.763020),
    (0.1242, 487.249273),
    (0.0938, 715.392902),
    (0.1448, 773.839490),
    (0.1374, 834.145546),
];

const HW_COEFFS: [(f64, f64, f64); 14] = [
    (22.23508, 1.52, 2.56),
    (183.310087, 7.62, 10.2),
    (325.152888, 1.56, 2.7),
    (380.197353, 4.15, 5.7),
    (439.150807, 0.2, 0.91),
    (448.001085, 1.63, 2.46),
    (474.689092, 0.76, 2.22),
    (488.490108, 0.26, 2.49),
    (556.935985, 7.81, 10.0),
    (620.70087, 1.25, 2.35),
    (752.033113, 16.2, 20.0),
    (916.171582, 1.47, 2.58),
    (970.315022, 1.36, 2.44),
    (987.926764, 1.6, 1.86),
];

/// Equivalent oxygen and water-vapour heights (km), P.676-12.
pub fn equivalent_heights_km(
    frequency_ghz: f64,
    pressure_hpa: f64,
    rho: f64,
    temperature_k: f64,
) -> (f64, f64) {
    let e = water_vapour_pressure(rho, temperature_k);
    let rp = (pressure_hpa + e) / 1013.25;
    let t1 = 5.1040 / (1.0 + 0.066 * rp.powf(-2.3))
        * (-((frequency_ghz - 59.7) / (2.87 + 12.4 * (-7.9 * rp).exp())).powi(2)).exp();
    let mut t2 = 0.0;
    for (ci, fi) in T2_COEFFS {
        t2 += (ci * (2.12 * rp).exp()) / ((frequency_ghz - fi).powi(2) + 0.025 * (2.2 * rp).exp());
    }
    let t3 = 0.0114 * frequency_ghz / (1.0 + 0.14 * rp.powf(-2.6))
        * (15.02 * frequency_ghz.powi(2) - 1353.0 * frequency_ghz + 5.333e4)
        / (frequency_ghz.powi(3) - 151.3 * frequency_ghz.powi(2) + 9629.0 * frequency_ghz - 6803.0);
    let a = 0.7832 + 0.00709 * (temperature_k - 273.15);
    let mut h0 = 6.1 * a / (1.0 + 0.17 * rp.powf(-1.1)) * (1.0 + t1 + t2 + t3);
    if frequency_ghz < 70.0 {
        h0 = h0.min(10.7 * rp.powf(0.3));
    }
    let a_w = 1.9298 - 0.04166 * (temperature_k - 273.15) + 0.0517 * rho;
    let b_w = 1.1674 - 0.00622 * (temperature_k - 273.15) + 0.0063 * rho;
    let sigmaw = 1.013 / (1.0 + (-8.6 * (rp - 0.57)).exp());
    let mut sum = 0.0;
    for (fi, ai, bi) in HW_COEFFS {
        sum += (ai * sigmaw) / ((frequency_ghz - fi).powi(2) + bi * sigmaw);
    }
    let hw = a_w + b_w * sum;
    (h0, hw)
}

fn zenith_water_vapour_attenuation(frequency_ghz: f64, v_t: f64, altitude_km: f64) -> Result<f64> {
    let f_ref = 20.6;
    let p_ref = 845.0;
    let rho_ref = v_t / 2.38;
    let t_ref_c = 14.0 * (0.22 * v_t / 2.38).ln() + 3.0;
    let t_ref_k = t_ref_c + 273.15;

    let a = 0.2048 * (-((frequency_ghz - 22.43) / 3.097).powi(2)).exp()
        + 0.2326 * (-((frequency_ghz - 183.5) / 4.096).powi(2)).exp()
        + 0.2073 * (-((frequency_ghz - 325.0) / 3.651).powi(2)).exp()
        - 0.1113;
    let b = 8.741e4 * (-0.587 * frequency_ghz).exp() + 312.2 * frequency_ghz.powf(-2.38) + 0.723;
    let h = altitude_km.clamp(0.0, 4.0);
    let gamma_f = gammaw_exact(frequency_ghz, p_ref, rho_ref, t_ref_k)?;
    let gamma_ref = gammaw_exact(f_ref, p_ref, rho_ref, t_ref_k)?;
    let term1 = 0.0176 * v_t * gamma_f / gamma_ref;
    if frequency_ghz < 20.0 {
        Ok(term1)
    } else {
        Ok(term1 * (a * h.powf(b) + 1.0))
    }
}

/// Gaseous slant-path attenuation (dB), P.676-12 Annex 2 approximation.
#[allow(clippy::too_many_arguments)]
pub fn gaseous_attenuation_slant_path_db(
    frequency_ghz: f64,
    elevation_deg: f64,
    rho: f64,
    pressure_hpa: f64,
    temperature_k: f64,
    v_t: Option<f64>,
    altitude_km: Option<f64>,
) -> Result<f64> {
    let gamma0 = gamma0_exact(frequency_ghz, pressure_hpa, rho, temperature_k)?;
    let gammaw = gammaw_exact(frequency_ghz, pressure_hpa, rho, temperature_k)?;
    let (h0, hw) = equivalent_heights_km(frequency_ghz, pressure_hpa, rho, temperature_k);
    let aw = match (v_t, altitude_km) {
        (Some(v_t), Some(altitude_km)) => {
            zenith_water_vapour_attenuation(frequency_ghz, v_t, altitude_km)?
        }
        _ => gammaw * hw,
    };
    let attenuation = (gamma0 * h0 + aw) / elevation_deg.to_radians().sin();
    Ok(attenuation.max(0.0))
}
