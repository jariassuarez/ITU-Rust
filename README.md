# ITU-Rust

Pure-Rust implementation of the ITU-R atmospheric propagation models used by
[Apogee](https://github.com/jariassuarez/Apogee). It is a line-by-line port of
the default model chain of [ITU-Rpy (`itur`) 0.4.0](https://github.com/inigodelportillo/ITU-Rpy):

- ITU-R P.618-13 slant-path total attenuation (rain, gases, clouds, scintillation)
- ITU-R P.676-12 gaseous attenuation (exact line-by-line specific attenuation with Annex 2 equivalent heights)
- ITU-R P.838-3 rain specific attenuation
- ITU-R P.837-7 rain rate (`R001`), P.839-4 rain height
- ITU-R P.840-7 cloud attenuation
- ITU-R P.453-13 wet-term radio refractivity
- ITU-R P.835-6 standard atmosphere
- ITU-R P.836-6 water vapour density and total columnar content
- ITU-R P.1510-1 surface temperature, P.1511-2 topography

Digital maps published with the ITU-R recommendations are embedded in
compressed form under `data/`. `scripts/extract_maps.py` documents their
provenance and regenerates them from an `itur` installation. The binary layout
uses zlib-compressed little-endian arrays; the large P.837 rain-rate and
P.1511 topography maps are quantized (`u16`/`i16`) and delta-encoded losslessly.
Ported algorithms follow the MIT-licensed ITU-Rpy implementation; the ITU-R
recommendation texts and maps are published by the ITU.

## Usage

```rust
use itu_rust::{AtmosphereInput, atmospheric_attenuation_slant_path};

let input = AtmosphereInput::new(43.6, 1.44, 19.0, 30.0, 0.1, 2.4);
let loss = atmospheric_attenuation_slant_path(&input)?;
println!("total = {} dB", loss.total_db);
```

## Validation

`tests/reference.rs` checks 240 reference cases generated directly with
`itur` 0.4.0 across five climates, frequencies from 1 to 90 GHz, elevations
5–90 deg, and unavailabilities 0.01–1%. The worst observed difference is
below `0.002 dB` (component and total). Regenerate the reference fixture with:

```bash
python3 scripts/extract_maps.py --data-dir /path/to/itur/data
```

## Development

```bash
cargo test
cargo clippy --all-targets -- -D warnings
cargo fmt --all -- --check
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps
```
