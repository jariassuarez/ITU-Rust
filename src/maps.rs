//! Embedded ITU-R digital maps (compressed) and value interpolation.
//!
//! Maps are extracted from the MIT-licensed `itur` (ITU-Rpy) 0.4.0 dataset,
//! which redistributes the digital maps published with the ITU-R
//! recommendations. The binary layout is documented in `scripts/extract_maps.py`.

use std::io::Read;
use std::sync::OnceLock;

use flate2::read::ZlibDecoder;

/// Error returned when an embedded map cannot be decoded.
#[derive(Debug, thiserror::Error)]
#[error("failed to decode embedded ITU-R map: {0}")]
pub struct MapError(pub String);

type MapResult<T> = Result<T, MapError>;

const R001_BYTES: &[u8] = include_bytes!("../data/r001_v7.bin.z");
const TOPO_BYTES: &[u8] = include_bytes!("../data/topo_v2.bin.z");
const T1510_BYTES: &[u8] = include_bytes!("../data/t1510_v1.bin.z");
const V836_V_BYTES: &[u8] = include_bytes!("../data/v836_v1.bin.z");
const V836_VSCH_BYTES: &[u8] = include_bytes!("../data/v836_vsch1.bin.z");
const V836_RHO_BYTES: &[u8] = include_bytes!("../data/v836_rho1.bin.z");
const V836_TOPO_BYTES: &[u8] = include_bytes!("../data/v836_topo0dot5.bin.z");
const V839_H0_BYTES: &[u8] = include_bytes!("../data/v839_h0.bin.z");
const V840_LRED_BYTES: &[u8] = include_bytes!("../data/v840_lred1.bin.z");
const V453_NWET_BYTES: &[u8] = include_bytes!("../data/v453_nwet50.bin.z");

// Grid metadata for the embedded maps (degrees).
const R001_ROWS: usize = 1441;
const R001_COLS: usize = 2881;
const R001_SCALE: f64 = 161.2 / 65535.0;

const TOPO_ROWS: usize = 2164;
const TOPO_COLS: usize = 4324;
const TOPO_LAT0: f64 = -90.0 - 0.125;
const TOPO_DLAT: f64 = 1.0 / 12.0;
const TOPO_LON0: f64 = -180.0 - 0.125;

const T1510_ROWS: usize = 241;
const T1510_COLS: usize = 481;

const V836_ROWS: usize = 161;
const V836_COLS: usize = 321;

const V836_TOPO_ROWS: usize = 363;
const V836_TOPO_COLS: usize = 723;
const V836_TOPO_LAT0: f64 = -90.5;
const V836_TOPO_DLAT: f64 = 0.5;
const V836_TOPO_LON0: f64 = -0.5;

const V839_ROWS: usize = 121;
const V839_COLS: usize = 241;

const V840_ROWS: usize = 161;
const V840_COLS: usize = 321;

const V453_ROWS: usize = 241;
const V453_COLS: usize = 481;

static R001_CELL: OnceLock<MapResult<Vec<u16>>> = OnceLock::new();
static TOPO_CELL: OnceLock<MapResult<Vec<i16>>> = OnceLock::new();
static T1510_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();
static V836_V_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();
static V836_VSCH_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();
static V836_RHO_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();
static V836_TOPO_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();
static V839_H0_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();
static V840_LRED_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();
static V453_NWET_CELL: OnceLock<MapResult<Vec<f32>>> = OnceLock::new();

fn zlib_decompress(bytes: &[u8]) -> MapResult<Vec<u8>> {
    let mut decoder = ZlibDecoder::new(bytes);
    let mut out = Vec::new();
    decoder
        .read_to_end(&mut out)
        .map_err(|e| MapError(e.to_string()))?;
    Ok(out)
}

fn decode_u16_delta(bytes: &[u8], rows: usize, cols: usize) -> MapResult<Vec<u16>> {
    let raw = zlib_decompress(bytes)?;
    let expected = rows * cols * 2;
    if raw.len() != expected {
        return Err(MapError(format!(
            "unexpected decoded length {}, expected {expected}",
            raw.len()
        )));
    }
    let words: Vec<u16> = raw
        .chunks_exact(2)
        .map(|c| u16::from_le_bytes([c[0], c[1]]))
        .collect();
    let stride = cols - 1;
    let mut out = vec![0_u16; rows * cols];
    for row in 0..rows {
        let mut acc = words[row];
        out[row * cols] = acc;
        for col in 1..cols {
            acc = acc.wrapping_add(words[rows + row * stride + col - 1]);
            out[row * cols + col] = acc;
        }
    }
    Ok(out)
}

fn decode_i16_delta(bytes: &[u8], rows: usize, cols: usize) -> MapResult<Vec<i16>> {
    let unsigned = decode_u16_delta(bytes, rows, cols)?;
    Ok(unsigned.into_iter().map(|value| value as i16).collect())
}

fn decode_f32(bytes: &[u8], rows: usize, cols: usize) -> MapResult<Vec<f32>> {
    let raw = zlib_decompress(bytes)?;
    let expected = rows * cols * 4;
    if raw.len() != expected {
        return Err(MapError(format!(
            "unexpected decoded length {}, expected {expected}",
            raw.len()
        )));
    }
    Ok(raw
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        .collect())
}

fn cached<T>(
    cell: &'static OnceLock<MapResult<T>>,
    init: impl FnOnce() -> MapResult<T>,
) -> Result<&'static T, MapError> {
    match cell.get_or_init(init) {
        Ok(data) => Ok(data),
        Err(e) => Err(MapError(e.0.clone())),
    }
}

fn grid_index(value: f64, start: f64, step: f64, len: usize) -> (usize, f64) {
    let pos = ((value - start) / step).clamp(0.0, (len - 1) as f64);
    let mut idx = pos.floor() as usize;
    let mut frac = pos - idx as f64;
    if idx >= len - 1 {
        idx = len - 2;
        frac = 1.0;
    }
    (idx, frac)
}

fn bilinear(
    rows: usize,
    cols: usize,
    lat0: f64,
    dlat: f64,
    lon0: f64,
    dlon: f64,
    value: impl Fn(usize, usize) -> f64,
    lat: f64,
    lon: f64,
) -> f64 {
    let (i, ty) = grid_index(lat, lat0, dlat, rows);
    let (j, tx) = grid_index(lon, lon0, dlon, cols);
    let v00 = value(i, j);
    let v01 = value(i, j + 1);
    let v10 = value(i + 1, j);
    let v11 = value(i + 1, j + 1);
    (v00 * (1.0 - tx) + v01 * tx) * (1.0 - ty) + (v10 * (1.0 - tx) + v11 * tx) * ty
}

fn searchsorted_left(len: usize, value: impl Fn(usize) -> f64, x: f64) -> usize {
    let mut lo = 0;
    let mut hi = len;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if value(mid) < x {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}

fn searchsorted_right(len: usize, value: impl Fn(usize) -> f64, x: f64) -> usize {
    let mut lo = 0;
    let mut hi = len;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if value(mid) <= x {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}

fn kernel(d: f64) -> f64 {
    let a = d.abs();
    if a <= 1.0 {
        1.5 * a.powi(3) - 2.5 * a.powi(2) + 1.0
    } else if a <= 2.0 {
        -0.5 * a.powi(3) + 2.5 * a.powi(2) - 4.0 * a + 2.0
    } else {
        0.0
    }
}

#[allow(clippy::too_many_arguments)]
fn bicubic(
    rows: usize,
    cols: usize,
    lat0: f64,
    dlat: f64,
    lon0: f64,
    dlon: f64,
    value: impl Fn(usize, usize) -> f64,
    lat: f64,
    lon: f64,
) -> f64 {
    // Match itur's _bicubic_2D_interpolator_reg indexing on the regular grid.
    let lat_len = rows - 2;
    let lon_len = cols - 2;
    let lat_row = |k: usize| lat0 + (k + 1) as f64 * dlat;
    let lon_row = |k: usize| lon0 + (k + 1) as f64 * dlon;

    let left = searchsorted_left(lat_len, lat_row, lat) as isize;
    let right = searchsorted_right(lat_len, lat_row, lat) as isize;
    let r_index = ((right - 1) + (left - 1)).div_euclid(2);
    let c_index = searchsorted_right(lon_len, lon_row, lon) as isize - 1;

    let r_base = r_index.clamp(0, rows as isize - 4) as usize;
    let c_base = c_index.clamp(0, cols as isize - 4) as usize;

    let lat_row0 = lat_row(0);
    let lon_row0 = lon_row(0);
    let r = (lat - lat_row0) / dlat + 1.0;
    let c = (lon - lon_row0) / dlon + 1.0;

    let mut result = 0.0;
    for di in 0..4 {
        let row_weight = kernel(r - (r_index + di as isize) as f64);
        if row_weight == 0.0 {
            continue;
        }
        let mut row_value = 0.0;
        for dj in 0..4 {
            let col_weight = kernel(c - (c_index + dj as isize) as f64);
            if col_weight == 0.0 {
                continue;
            }
            row_value += value(r_base + di, c_base + dj) * col_weight;
        }
        result += row_value * row_weight;
    }
    result
}

fn normalize_lon_signed(lon: f64) -> f64 {
    let mut wrapped = lon.rem_euclid(360.0);
    if wrapped > 180.0 {
        wrapped -= 360.0;
    }
    wrapped
}

fn normalize_lon_360(lon: f64) -> f64 {
    lon.rem_euclid(360.0)
}

/// Topographic altitude (P.1511-2, km above mean sea level).
pub fn topographic_altitude_km(lat: f64, lon: f64) -> Result<f64, MapError> {
    let data = cached(&TOPO_CELL, || {
        decode_i16_delta(TOPO_BYTES, TOPO_ROWS, TOPO_COLS)
    })?;
    let lon = normalize_lon_signed(lon);
    let meters = bicubic(
        TOPO_ROWS,
        TOPO_COLS,
        TOPO_LAT0,
        TOPO_DLAT,
        TOPO_LON0,
        TOPO_DLAT,
        |r, c| f64::from(data[r * TOPO_COLS + c]),
        lat,
        lon,
    );
    Ok(meters / 1000.0)
}

/// Annual mean surface temperature (P.1510-1, Kelvin).
pub fn surface_mean_temperature_k(lat: f64, lon: f64) -> Result<f64, MapError> {
    let data = cached(&T1510_CELL, || {
        decode_f32(T1510_BYTES, T1510_ROWS, T1510_COLS)
    })?;
    let lon = normalize_lon_signed(lon);
    Ok(bilinear(
        T1510_ROWS,
        T1510_COLS,
        -90.0,
        0.75,
        -180.0,
        0.75,
        |r, c| f64::from(data[r * T1510_COLS + c]),
        lat,
        lon,
    ))
}

/// Rain rate exceeded for 0.01% of an average year (P.837-7, mm/h).
pub fn rainfall_rate_r001(lat: f64, lon: f64) -> Result<f64, MapError> {
    let data = cached(&R001_CELL, || {
        decode_u16_delta(R001_BYTES, R001_ROWS, R001_COLS)
    })?;
    let lon = normalize_lon_signed(lon);
    let value = bilinear(
        R001_ROWS,
        R001_COLS,
        -90.0,
        0.125,
        -180.0,
        0.125,
        |r, c| f64::from(data[r * R001_COLS + c]),
        lat,
        lon,
    );
    Ok(value * R001_SCALE)
}

/// Mean rain height (P.839-4, km).
pub fn rain_height_km(lat: f64, lon: f64) -> Result<f64, MapError> {
    let data = cached(&V839_H0_CELL, || {
        decode_f32(V839_H0_BYTES, V839_ROWS, V839_COLS)
    })?;
    let lon = normalize_lon_360(lon);
    let h0 = bilinear(
        V839_ROWS,
        V839_COLS,
        -90.0,
        1.5,
        0.0,
        1.5,
        |r, c| f64::from(data[r * V839_COLS + c]),
        lat,
        lon,
    );
    Ok(h0 + 0.36)
}

/// Columnar reduced liquid water content for 1% of the year (P.840-7, kg/m2).
pub fn reduced_liquid_water_p1(lat: f64, lon: f64) -> Result<f64, MapError> {
    let data = cached(&V840_LRED_CELL, || {
        decode_f32(V840_LRED_BYTES, V840_ROWS, V840_COLS)
    })?;
    let lon = normalize_lon_360(lon);
    Ok(bilinear(
        V840_ROWS,
        V840_COLS,
        -90.0,
        1.125,
        0.0,
        1.125,
        |r, c| f64::from(data[r * V840_COLS + c]),
        lat,
        lon,
    ))
}

/// Annual wet-term radio refractivity map at 50% (P.453-13, N-units).
pub fn wet_term_refractivity_p50(lat: f64, lon: f64) -> Result<f64, MapError> {
    let data = cached(&V453_NWET_CELL, || {
        decode_f32(V453_NWET_BYTES, V453_ROWS, V453_COLS)
    })?;
    let lon = normalize_lon_signed(lon);
    Ok(bilinear(
        V453_ROWS,
        V453_COLS,
        -90.0,
        0.75,
        -180.0,
        0.75,
        |r, c| f64::from(data[r * V453_COLS + c]),
        lat,
        lon,
    ))
}

fn v836_map_value(
    cell: &'static OnceLock<MapResult<Vec<f32>>>,
    bytes: &'static [u8],
    row: isize,
    col: usize,
) -> Result<f64, MapError> {
    let data = cached(cell, || decode_f32(bytes, V836_ROWS, V836_COLS))?;
    let row = row.clamp(0, V836_ROWS as isize - 1) as usize;
    let col = col.min(V836_COLS - 1);
    Ok(f64::from(data[row * V836_COLS + col]))
}

fn v836_topo_value(lat: f64, lon: f64) -> Result<f64, MapError> {
    let data = cached(&V836_TOPO_CELL, || {
        decode_f32(V836_TOPO_BYTES, V836_TOPO_ROWS, V836_TOPO_COLS)
    })?;
    Ok(bicubic(
        V836_TOPO_ROWS,
        V836_TOPO_COLS,
        V836_TOPO_LAT0,
        V836_TOPO_DLAT,
        V836_TOPO_LON0,
        V836_TOPO_DLAT,
        |r, c| f64::from(data[r * V836_TOPO_COLS + c]),
        lat,
        lon,
    ))
}

/// P.836-6 water-vapour quantity interpolated at `p_c = 1%` with altitude
/// scaling. `select` picks surface density or total water vapour content.
pub fn water_vapour_p1(
    lat: f64,
    lon: f64,
    site_altitude_km: f64,
    total_content: bool,
) -> Result<f64, MapError> {
    let lon = normalize_lon_360(lon);
    let r_float = (-(lat - 90.0) / 1.125).floor();
    let c_float = (lon / 1.125).floor();
    let r = r_float as isize;
    let c = c_float as usize;
    let r_weight = -(lat - 90.0) / 1.125;
    let c_weight = lon / 1.125;

    let (data_cell, data_bytes, vsch_cell, vsch_bytes) = if total_content {
        (&V836_V_CELL, V836_V_BYTES, &V836_VSCH_CELL, V836_VSCH_BYTES)
    } else {
        (
            &V836_RHO_CELL,
            V836_RHO_BYTES,
            &V836_VSCH_CELL,
            V836_VSCH_BYTES,
        )
    };

    let corner_specs = [
        (r, c, 90.0 - r as f64 * 1.125, c as f64 * 1.125),
        (r + 1, c, 90.0 - (r + 1) as f64 * 1.125, c as f64 * 1.125),
        (r, c + 1, 90.0 - r as f64 * 1.125, (c + 1) as f64 * 1.125),
        (
            r + 1,
            c + 1,
            90.0 - (r + 1) as f64 * 1.125,
            (c + 1) as f64 * 1.125,
        ),
    ];

    let mut values = [0.0_f64; 4];
    for (index, (row, col, corner_lat, corner_lon)) in corner_specs.into_iter().enumerate() {
        let row_eff = (V836_ROWS as isize - 1) - row;
        let col_eff = col;
        let mut value = v836_map_value(data_cell, data_bytes, row_eff, col_eff)?;
        let vsch = v836_map_value(vsch_cell, vsch_bytes, row_eff, col_eff)?;
        let altitude_res = v836_topo_value(corner_lat, corner_lon.rem_euclid(360.0))?;
        value *= (-(site_altitude_km - altitude_res) / vsch).exp();
        values[index] = value;
    }

    let w_r0 = (r + 1) as f64 - r_weight;
    let w_r1 = r_weight - r as f64;
    let w_c0 = (c + 1) as f64 - c_weight;
    let w_c1 = c_weight - c as f64;
    Ok(values[0] * w_r0 * w_c0
        + values[1] * w_r1 * w_c0
        + values[2] * w_r0 * w_c1
        + values[3] * w_r1 * w_c1)
}
