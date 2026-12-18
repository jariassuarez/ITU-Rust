#!/usr/bin/env python3
"""Extract and compress ITU-R reference maps into data/*.bin.z.

Run from the ITU-Rust repository root with a Python environment that has the
`itur` package (0.4.x) and numpy installed:

    python3 scripts/extract_maps.py --data-dir /path/to/itur/data

The script also regenerates `tests/fixtures/itur_reference.json`, a set of
reference outputs computed directly with ITU-Rpy for regression tests.
"""

from __future__ import annotations

import argparse
import json
import random
import zlib
from pathlib import Path

import numpy as np


def write_zlib(path: Path, raw: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(zlib.compress(raw, 9))


def encode_u16_delta(values: np.ndarray) -> bytes:
    """Encode a 2D array as first column u16 + column-wise u16 deltas (mod 2^16)."""
    values = np.asarray(values, dtype=np.uint16)
    first = values[:, :1].astype("<u2")
    deltas = (values[:, 1:].astype(np.int32) - values[:, :-1].astype(np.int32)) % 65536
    return first.tobytes() + deltas.astype("<u2").tobytes()


def encode_i16_delta(values: np.ndarray) -> bytes:
    """Encode a 2D signed i16 array as two's-complement u16 deltas."""
    u16 = (np.asarray(values, dtype=np.int16).astype(np.int32) & 0xFFFF).astype(
        np.uint16
    )
    return encode_u16_delta(u16)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, required=True)
    args = parser.parse_args()
    data_dir: Path = args.data_dir

    repo = Path(__file__).resolve().parents[1]
    out_dir = repo / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    load = lambda name: np.load(data_dir / name)["arr_0"]

    # P.837-7 R001 map: rows = lat (-90..90, 0.125 deg), cols = lon (-180..180).
    r001 = load("837/v7_r001.npz")
    assert r001.shape == (1441, 2881)
    r001_q = np.clip(np.round(r001 / 161.2 * 65535.0), 0, 65535).astype(np.uint16)
    write_zlib(out_dir / "r001_v7.bin.z", encode_u16_delta(r001_q))

    # P.1511-2 topography (meters), effective orientation after itur's load flip:
    # lat ascending (-90.125..90.125, 1/12 deg), lon ascending (-180.125..180.125).
    topo = np.flipud(load("1511/v2_topo.npz"))
    assert topo.shape == (2164, 4324)
    topo_q = np.clip(np.round(topo), -32768, 32767).astype(np.int16)
    write_zlib(out_dir / "topo_v2.bin.z", encode_i16_delta(topo_q))

    # P.1510-1 annual mean surface temperature (K): lat ascending -90..90,
    # lon ascending -180..180, 0.75 deg grid.
    t1510 = load("1510/v1_t_annual.npz")
    assert t1510.shape == (241, 481)
    write_zlib(out_dir / "t1510_v1.bin.z", t1510.astype("<f4").tobytes())

    # P.836-6 p=1 maps: effective orientation is lat ascending -90..90 (flipped),
    # lon 0..360, 1.125 deg grid.
    for src, dst in (
        ("836/v6_v_1.npz", "v836_v1.bin.z"),
        ("836/v6_vsch_1.npz", "v836_vsch1.bin.z"),
        ("836/v6_rho_1.npz", "v836_rho1.bin.z"),
    ):
        arr = np.flipud(load(src))
        assert arr.shape == (161, 321)
        write_zlib(out_dir / dst, arr.astype("<f4").tobytes())

    # P.836-6 0.5 deg topography used for the altitude correction (km):
    # load_data_interpolator default flip_ud=True + bicubic => flipped latitude,
    # lat -90.5..90.5, lon -0.5..360.5, 0.5 deg grid.
    topo836 = np.flipud(load("836/v6_topo_0dot5.npz"))
    assert topo836.shape == (363, 723)
    write_zlib(out_dir / "v836_topo0dot5.bin.z", topo836.astype("<f4").tobytes())

    # P.839-4 zero-degree isotherm height (km): effective orientation flipped
    # latitude (-90..90 ascending), lon 0..360, 1.5 deg grid.
    h0 = np.flipud(load("839/v4_esa0height.npz"))
    assert h0.shape == (121, 241)
    write_zlib(out_dir / "v839_h0.bin.z", h0.astype("<f4").tobytes())

    # P.840-7 p=1 reduced liquid water content (kg/m2): effective orientation
    # flipped latitude (-90..90 ascending), lon 0..360, 1.125 deg grid.
    lred = np.flipud(load("840/v7_lred_1.npz"))
    assert lred.shape == (161, 321)
    write_zlib(out_dir / "v840_lred1.bin.z", lred.astype("<f4").tobytes())

    # P.453-13 Nwet p=50 map: effective orientation is the original file
    # (lat ascending -90..90, lon ascending -180..180, 0.75 deg grid).
    nwet = load("453/v13_nwet_annual_50.npz")
    assert nwet.shape == (241, 481)
    write_zlib(out_dir / "v453_nwet50.bin.z", nwet.astype("<f4").tobytes())

    # P.676-12 line tables (plain CSV text).
    for name in ("v12_lines_oxygen.txt", "v12_lines_water_vapour.txt"):
        (out_dir / name).write_text(
            (data_dir / "676" / name).read_text(encoding="utf-8"), encoding="utf-8"
        )

    # Generate an ITU-Rpy reference fixture with exact (unrounded) inputs.
    import itur

    rng = random.Random(20260101)
    samples = []

    def add_sample(lat, lon, f, el, p, d):
        out = itur.atmospheric_attenuation_slant_path(
            lat, lon, f, el, p, d, return_contributions=True
        )
        ag, ac, ar, asc, total = [float(x.value) for x in out]
        samples.append(
            {
                "inputs": {
                    "latitude_deg": lat,
                    "longitude_deg": lon,
                    "frequency_ghz": f,
                    "elevation_deg": el,
                    "unavailability_percent": p,
                    "antenna_diameter_m": d,
                },
                "outputs": {
                    "gaseous_db": ag,
                    "cloud_db": ac,
                    "rain_db": ar,
                    "scintillation_db": asc,
                    "total_db": total,
                },
            }
        )

    # Fixed diagnostic cases (3 climates x frequencies x elevations).
    locations = [
        (43.6, 1.44),
        (5.16, -52.64),
        (78.23, 15.41),
        (-33.87, 151.21),
        (0.0, 0.0),
    ]
    for lat, lon in locations:
        for f in (1.0, 2.2, 12.0, 19.0, 29.0, 50.0, 70.0, 90.0):
            for el in (5.0, 30.0, 90.0):
                add_sample(lat, lon, f, el, 0.1, 2.4)

    # Deterministic pseudo-random coverage.
    for _ in range(120):
        lat = rng.uniform(-85.0, 85.0)
        lon = rng.uniform(-180.0, 180.0)
        f = rng.choice([1.0, 1.575, 2.2, 4.0, 6.0, 10.0, 12.0, 14.0, 19.0, 23.0,
                        29.0, 38.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0])
        el = rng.choice([5.0, 8.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0])
        p = rng.choice([0.01, 0.05, 0.1, 0.5, 1.0])
        d = rng.choice([0.6, 1.2, 2.4, 4.5])
        add_sample(lat, lon, f, el, p, d)

    fixture_dir = repo / "tests" / "fixtures"
    fixture_dir.mkdir(parents=True, exist_ok=True)
    (fixture_dir / "itur_reference.json").write_text(
        json.dumps({"samples": samples}, indent=1) + "\n", encoding="utf-8"
    )
    print(f"wrote {len(samples)} reference samples and compressed maps to {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
