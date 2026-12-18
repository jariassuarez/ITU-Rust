//! Pure-Rust implementation of the ITU-R atmospheric propagation models used
//! by Apogee.
//!
//! The prediction chain follows ITU-Rpy (`itur` 0.4.0) defaults:
//! P.618-13 slant-path statistics using P.676-12 gaseous attenuation,
//! P.838-3 rain specific attenuation, P.837-7 rain rate, P.839-4 rain height,
//! P.840-7 clouds, P.453-13 wet-term refractivity, P.835-6 standard atmosphere,
//! P.836-6 water vapour, P.1510-1 surface temperature and P.1511-2 topography.
//!
//! Digital maps are embedded in compressed form; see `scripts/extract_maps.py`
//! for their provenance and binary layout.
//!
//! # Example
//!
//! ```
//! use itu_rust::{AtmosphereInput, atmospheric_attenuation_slant_path};
//!
//! let input = AtmosphereInput::new(43.6, 1.44, 19.0, 30.0, 0.1, 2.4);
//! let loss = atmospheric_attenuation_slant_path(&input)?;
//! assert!(loss.total_db > 0.0);
//! # Ok::<(), itu_rust::Error>(())
//! ```

#![forbid(unsafe_code)]
#![warn(missing_docs)]
#![allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::too_many_lines,
    clippy::unreadable_literal,
    clippy::suboptimal_flops,
    clippy::if_same_then_else,
    clippy::float_cmp,
    clippy::missing_errors_doc,
    clippy::must_use_candidate,
    clippy::type_complexity,
    clippy::too_many_arguments
)]

pub mod atmosphere;
pub mod cloud;
pub mod gas;
pub mod maps;
pub mod rain;
pub mod scintillation;

pub use atmosphere::{
    AtmosphereInput, AtmosphericLoss, atmospheric_attenuation_db,
    atmospheric_attenuation_slant_path, standard_pressure_hpa,
};
pub use cloud::{cloud_attenuation_db, cloud_specific_attenuation};
pub use gas::{
    equivalent_heights_km, gamma0_exact, gammaw_exact, gaseous_attenuation_slant_path_db,
};
pub use maps::MapError;
pub use rain::{rain_attenuation_db, rain_specific_attenuation_coefficients};
pub use scintillation::scintillation_attenuation_db;

/// Errors returned by the ITU-R models.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// An input value was outside the valid physical or model range.
    #[error("invalid input: {0}")]
    InvalidInput(&'static str),
    /// An embedded map could not be decoded.
    #[error(transparent)]
    Map(#[from] MapError),
    /// An embedded line table could not be parsed.
    #[error("invalid embedded line table: {0}")]
    LineTable(String),
}

/// Result alias for the ITU-R models.
pub type Result<T> = std::result::Result<T, Error>;
