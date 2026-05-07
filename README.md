# Galini — Wildfire Smoke Dispersion Model

Galini is a Fortran-based Gaussian plume smoke dispersion model for wildfires. It consumes raster fire behaviour outputs (fireline intensity, rate of spread, time of arrival) together with a RAWS weather time series, and produces a time-series concentration raster that can be rendered as a video with the included Python script.

---

## How it works

For each simulation timestep Galini:

1. Identifies all actively burning grid cells from the time-of-arrival raster.
2. Computes per-cell flaming and smoldering emission rates using Briggs plume-rise and a two-phase emission multiplier model.
3. Evaluates the Gaussian plume equation (with ground reflection) at every receptor cell for every active source.
4. Accumulates concentration and writes one band to the output BSQ raster.

Atmospheric stability class (Pasquill A–F) is re-evaluated every hour from the weather record using solar elevation, wind speed, and cloud cover. Wind is interpolated hourly using shortest-path circular interpolation for direction.

---

## Dependencies

| Dependency | Purpose |
|---|---|
| `gfortran` (≥ 9) with OpenMP | Compile and run the model |
| GDAL command-line tools (`gdal_translate`, `gdalsrsinfo`, `gdalinfo`) | Raster I/O and coordinate reference system lookup |
| Python 3 + `gdal`, `numpy`, `Pillow`, `matplotlib`, `ffmpeg` | `render_results.py` visualisation script |

---

## Building

```bash
make
```

The binary is placed at `bin/galini`. To clean:

```bash
make clean
```

---

## Running

```bash
galini path/to/namelist.data
```

Galini is designed to be run from the directory containing your input data. The namelist file controls all paths and parameters — see the configuration section below.

### Benchmark example

```bash
cd "benchmark/1. Flat Point/galini"
galini galini.data
```

---

## Configuration (namelist file)

The namelist file contains three groups.

### `&PATHS`

| Parameter | Description |
|---|---|
| `INPUTS_DIR` | Directory containing static inputs (DEM, M10) |
| `FIRE_DIR` | Directory containing fire behaviour rasters from ELMFIRE |
| `OUTPUTS_DIR` | Directory where output BSQ/GeoTIFF files are written |
| `DEM_FILENAME` | Digital elevation model (GeoTIFF) |
| `DEM_FIRE_FILENAME` | Optional separate DEM for the fire domain (defaults to `DEM_FILENAME` if blank) |
| `FLIN_FILENAME` | Fireline intensity raster (kW/m) |
| `AT_FILENAME` | Time-of-arrival raster (seconds) |
| `ROS_FILENAME` | Rate of spread raster (m/min) |
| `M10_FILENAME` | 10-hour fuel moisture raster (single or multi-band hourly) |
| `WXS_FILENAME` | RAWS weather station file |
| `RAWS_HEIGHT` | Anemometer height at weather station (m, default 10) |

### `&MISC`

| Parameter | Description |
|---|---|
| `SCRATCH_DIR` | Temporary directory for intermediate BSQ conversions |
| `PATH_TO_GDAL` | Path to GDAL binaries (e.g. `/usr/bin`) |
| `CONVERT_TO_GEOTIFF` | Convert output BSQ to GeoTIFF on completion (`.TRUE.`/`.FALSE.`) |
| `WXS_UTC_OFFSET` | Hours offset from UTC for the weather station local time |
| `WXS_IN_UTC` | Whether weather timestamps are already in UTC |

### `&SIMULATOR`

| Parameter | Default | Description |
|---|---|---|
| `TIMESTEP` | `10.0` | Simulation timestep (seconds) |
| `FLAMING_TIME` | `60.0` | Duration of flaming phase per cell (seconds) |
| `SMOLDERING_TIME` | `3600.0` | Duration of smoldering phase per cell (seconds) |
| `INJECTION_HEIGHT_CONVERGENCE` | `0.05` | Convergence tolerance for iterative Briggs plume-rise |
| `DRY_WOOD_CALORIFIC_VALUE` | `19.0` | Dry wood calorific value (MJ/kg) |
| `PM_EMISSION_FACTOR_FLAMING` | `17.4` | PM emission factor, flaming (g/kg) |
| `PM_EMISSION_FACTOR_SMOLDERING` | `49.8` | PM emission factor, smoldering (g/kg) |
| `DEBUG` | `.FALSE.` | Write per-timestep flaming/smoldering multiplier rasters |

### Example namelist

```fortran
&PATHS
INPUTS_DIR  = './inputs/'
FIRE_DIR    = './outputs/'
OUTPUTS_DIR = './galini/'
DEM_FILENAME = 'dem.tif'
FLIN_FILENAME = 'flin_0000001_0036025.tif'
WXS_FILENAME  = 'weather.wxs'
AT_FILENAME   = 'time_of_arrival_0000001_0036025.tif'
ROS_FILENAME  = 'vs_0000001_0036025.tif'
M10_FILENAME  = 'm10.tif'
/

&MISC
SCRATCH_DIR  = 'scratch/'
PATH_TO_GDAL = '/usr/bin/'
/

&SIMULATOR
FLAMING_TIME    = 180.0
SMOLDERING_TIME = 3600.0
TIMESTEP        = 120
DEBUG           = .TRUE.
/
```

---

## Inputs

| File | Format | Notes |
|---|---|---|
| DEM | GeoTIFF, Float32 | Terrain elevation (metres) |
| Fireline intensity | GeoTIFF, Float32 | kW/m, from ELMFIRE |
| Time of arrival | GeoTIFF, Float32 | Seconds since simulation start, from ELMFIRE |
| Rate of spread | GeoTIFF, Float32 | m/min, from ELMFIRE |
| 10-hr fuel moisture | GeoTIFF, Float32 or Int16 | Single band, or one band per hour |
| Weather (`*.wxs`) | RAWS format | Hourly records; wind direction is FROM direction (degrees true north) |

---

## Outputs

Galini writes multi-band GeoTIFF files to `OUTPUTS_DIR`, one band per timestep:

| File | Contents |
|---|---|
| `galini.tif` | PM concentration (µg/m³) at 1 m AGL |
| `flaming_mult.tif` | Flaming emission multiplier per cell *(DEBUG only)* |
| `smoldering_mult.tif` | Smoldering emission multiplier per cell *(DEBUG only)* |

---

## Visualisation

`render_results.py` reads the three output GeoTIFFs from the **current working directory** and produces `galini_output.mp4` (1920×1080, 10 fps).

```bash
cd path/to/galini/output
python /path/to/galini/render_results.py
```

Layer compositing order (bottom to top): smoke concentration (hot colormap, variable opacity) → flaming (green) → smoldering (blue).

---

## Project structure

```
galini/
├── src/
│   ├── galini.f95            # Main program
│   ├── galini_vars.f95       # Global types and variables
│   ├── galini_namelists.f95  # Namelist I/O
│   ├── galini_io.f95         # Raster and weather file I/O
│   ├── galini_subs.f95       # Dispersion physics
│   └── galini_atmoStab.f95   # Atmospheric stability classification
├── bin/                      # Compiled binary (generated)
├── benchmark/                # Example test cases
├── render_results.py         # Video rendering script
└── Makefile
```
