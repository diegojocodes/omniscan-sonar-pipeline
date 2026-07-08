---
output:
  html_document: default
  pdf_document: default
---
# omniscan-sonar-pipeline

Convert raw **Cerulean Omniscan 3D 450 SS** sonar logs (`.svlz` / `.svlog` files
recorded by [SonarView](https://ceruleansonar.com/sonarview/)) into
georeferenced GIS layers — no commercial sidescan software required.

Two products per survey:

| Product | Contents | Format |
|---|---|---|
| `backscatter_<date>.tif` | Sidescan intensity mosaic (seafloor texture, targets, shadows) | 8-bit GeoTIFF, display-stretched |
| `bathy_<date>.tif` | Bathymetry surface (depth in meters) | Float32 GeoTIFF, NoData = NaN |

Both drop straight into QGIS or ArcGIS Pro with correct georeferencing
(WGS 84 / UTM, auto-selected from the survey location).

![Example backscatter mosaic](docs/example_backscatter.png)

## How it works

SonarView `.svlz` logs are gzip-compressed streams of
[Cerulean Ping Protocol](https://docs.ceruleansonar.com/c/cerulean-ping-protocol)
packets. The pipeline reads them directly:

- **`os_mono_profile` (2198)** — sidescan intensity pings
- **`OS3D_POINT_SET` (3104)** — 3D soundings (angle / time-of-flight / power)
- **`ATTITUDE_REPORT` (504)** — per-transducer IMU up-vector, used for
  roll-compensated depth
- **MAVLink JSON (150)** — `GLOBAL_POSITION_INT` boat position + heading

Each ping is georeferenced from the most recent GPS fix, projected along the
port/starboard beam, and binned into a UTM grid.

Developed with the sonar mounted on a
[Blue Robotics BlueBoat](https://bluerobotics.com/product-category/boat/blueboat/)
ASV, with the boat's ArduPilot/MAVLink telemetry feeding position and heading
into SonarView. Any setup that logs a position feed into SonarView (MAVLink or
NMEA) should work the same way.

## Requirements

- Python ≥ 3.10 with `numpy`, `rasterio`, `pyproj`, `matplotlib`

```
pip3 install numpy rasterio pyproj matplotlib
```

- Logs must be recorded with a vehicle position feed active in SonarView
  (e.g. BlueBoat MAVLink telemetry, or NMEA); logs without GPS cannot be
  georeferenced.

## Usage

```bash
# 1. Parse each log file
python3 parse_one.py   survey.svlz  p1.npz     # sidescan pings
python3 parse3d_one.py survey.svlz  d1.npz     # 3D soundings

# 2. Backscatter mosaic (0.10 m cells)
python3 grid_all.py acc.npz 0.10 p1.npz p2.npz p3.npz \
        --stat max --max-turn 1.0 --min-speed 0.04
python3 write_tif.py acc.npz backscatter_2026-06-17.tif preview.png

# 3. Bathymetry (0.5 m cells)
python3 grid_bathy.py bathy_2026-06-17.tif 0.5 d1.npz d2.npz d3.npz \
        --max-turn 1.0 --min-speed 0.04
```

### Options

| Flag | Typical | Effect |
|---|---|---|
| `RES` (positional) | `0.10` backscatter / `0.5` bathy | Grid cell size, meters |
| `--stat max` | backscatter only | Strongest return per cell (crisp texture); default is mean |
| `--max-turn N` | `1.0` | Drop pings while heading changes > N deg/ping (~20 pings/s). Removes smeared turn fans |
| `--min-speed N` | `0.04` | Drop pings while boat speed < N m/ping (0.04 ≈ 0.8 m/s). Removes loiter/pivot sweeps |

Intermediate `.npz` files are disposable — delete after the GeoTIFFs are
verified. Keep the raw `.svlz` files forever.

## GIS tips

- **QGIS**: singleband pseudocolor. Backscatter looks best with a copper ramp
  (black → `#6b4218` → `#d99a4e` → `#f4e3bd`); bathymetry with an inverted
  Turbo ramp (red = shallow). Layer backscatter above bathymetry — depth
  colors fill the nadir gaps.
- **Growing a site over time**: date-stamp the outputs, then combine surveys
  with a QGIS Virtual Raster (`Raster → Miscellaneous → Build Virtual Raster`)
  or an ArcGIS Pro Mosaic Dataset.
- A full step-by-step SOP (QGIS + ArcGIS Pro) is in
  [`docs/SOP_Omniscan3D_Processing.docx`](docs/SOP_Omniscan3D_Processing.docx).

## Limitations

- Depths are relative to the transducer (~water surface); no tide correction.
- Backscatter is plotted at slant range (no bottom-track correction) — fine in
  shallow water, slight outward stretch in deep.
- Backscatter GeoTIFF is display-stretched per survey; not calibrated for
  quantitative acoustic analysis.
- Bathymetry keeps soundings above Cerulean's "medium" power threshold and
  needs ≥ 2 soundings per cell.

## License

MIT — see [LICENSE](LICENSE).

Not affiliated with Cerulean Sonar. Packet formats per their
[public documentation](https://docs.ceruleansonar.com/).
