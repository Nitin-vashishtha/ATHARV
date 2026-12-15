# ATHARV — Aditya-L1 Magnetometer support

> This document covers the **Aditya-L1 extension** to ATHARV. For the original
> tool, see [`README.md`](README.md) and the upstream repository.

ATHARV takes magnetic field measurements made by a single spacecraft as a
coronal mass ejection sweeps past it, and reconstructs what the cloud's internal
magnetic structure looked like *frozen at one instant* — turning a time series
into a picture of a three-dimensional object.

This fork extends it to the **Aditya-L1 Magnetometer (MAG)** payload, reading
Level-2 netCDF files downloaded from ISSDC.

---

## Credit and provenance

**ATHARV was created by [Vivek Menon](https://github.com/vivekmenon42)**
(Indian Institute of Science), and is released under the MIT License,
© 2025 Vivek Menon.

- **Original repository:** https://github.com/vivekmenon42/ATHARV
- **Original project note:** *"This is a pre-publication companion website for a
  manuscript currently under preparation."*

All of the underlying physics — the coordinate transformations, the self-similar
expansion model, the remapping mathematics and the plotting design — is Vivek's
work. The Aditya-L1 additions are confined to new files and do not modify the
original analysis code or its `README.md`.

> **If you use this tool, cite the original ATHARV work.** The accompanying
> manuscript is still in preparation; check the upstream repository for the
> citation once it is published.

### What this fork adds

| File | Status |
|---|---|
| `ATHARV.ipynb` | **Unmodified** from upstream |
| `solgaleo.py` | **Unmodified** from upstream |
| `aditya_l1.py` | **New** — Aditya-L1 MAG loader, coordinate transforms, plots |
| `ATHARV_AL1.ipynb` | **New** — plain notebook for Aditya-L1 data |
| `ATHARV_AL1_app.ipynb` | **New** — interactive widget version for Voila hosting |
| `requirements.txt` | Two added dependencies (`netCDF4`, `imageio-ffmpeg`) |

---

## What the tool does

A spacecraft measuring a passing CME records **B(t)** at a single point in space.
ATHARV converts that into **B(r)** — the field as a function of position — by
asking, for each measurement, *where was that parcel of plasma at a common
reference time?*

The pipeline is:

1. **Acquire** magnetic field, solar wind velocity, and spacecraft position
2. **Filter** out bad and missing samples
3. **Transform** into a heliocentric frame aligned with the spacecraft trajectory
4. **Remap** each measurement time onto the position its plasma parcel occupied
   at the reference instant. Two methods are available:
   - **Expansion-corrected** — fits the CME's self-similar expansion rate `α`
     from the velocity gradient across the magnetic obstacle, and corrects the
     field magnitude for the "ageing" effect, `B'(t_c) = f(t)² B(t)` where
     `f(t) = 1 + α(t − t_c)`. Falls back automatically if the fit is singular.
   - **Simple** — direct `∫V dt` integration. More robust, but overestimates
     lengths for expanding structures.
5. **Render** the result as a 3D vector field, animated through a full rotation

---

## Output products

| Product | Format | Needs velocity? | What it shows |
|---|---|---|---|
| **Spatial ATHARV** | GIF / MP4 | **Yes** | The reconstructed 3D magnetic structure. One arrow per measurement at its remapped position, coloured by \|B\|, with a floor scatter of the radial component. The primary scientific output. |
| **Temporal ATHARV** | GIF / MP4 | No | The same vectors drawn against a *time* axis instead of position. Useful as a direct comparison against the spatial reconstruction. |
| **Hodogram** | PNG | No | `B_N` against `B_T`, coloured by time, on a polar grid. A rotating flux rope traces a smooth arc; quiet solar wind scribbles a blob. |
| **Angle vs time** | PNG | No | Unwrapped angle of **B** in the T–N plane, coloured by \|B\|. A monotonic ramp of a few hundred degrees is the signature of a flux rope. |

Animations are a full 360° azimuthal sweep of the 3D axes.

Output files are written to the working directory, named
`{EVENT}_{START}-{END}_{SPACECRAFT}-{product}.{ext}` — for example
`AL1_2026-07-25_20260725T000000-20260725T235950_AdityaL1-temporal.gif`.

The span carries the **time as well as the date at both ends**, so products
from different parts of the same day are distinguishable and cannot overwrite
each other. Every figure also prints the interval it covers in its top-left
corner.

### Why Spatial ATHARV needs velocity

Mapping *time* to *position* is an integral of velocity. A magnetometer alone
cannot supply it. The three field-only products are always available; the
spatial reconstruction requires a plasma instrument or an external velocity
dataset.

---

## Data sources

### Upstream: `ATHARV.ipynb`

Fetches everything at run time — no local data files needed, but an internet
connection is required.

| Spacecraft | Field | Velocity |
|---|---|---|
| Wind | `WI_H3-RTN_MFI` | `WI_H1_SWE_RTN` |
| STEREO-A | `STA_L2_MAGPLASMA_1M` | (same dataset, bulk speed only) |
| Parker Solar Probe | `PSP_FLD_L2_MAG_RTN_1MIN` | `PSP_SWP_SPC_L3I` |
| Solar Orbiter | `SOLO_L2_MAG-RTN-NORMAL-1-MINUTE` | `SOLO_L2_SWA-PAS-GRND-MOM` |

Magnetic field and plasma data come from **NASA CDAWeb** (`cdasws`); spacecraft
positions come from **JPL Horizons** via `sunpy`.

### This fork: `ATHARV_AL1.ipynb`

Reads **local Aditya-L1 MAG Level-2 netCDF files**, downloaded manually from the
[ISSDC Pradan portal](https://pradan.issdc.gov.in/al1). Aditya-L1 is not
available through CDAWeb.

Level-2 files are named `L2_AL1_MAG_YYYYMMDD_VMN.nc` and contain a full day of
10-second averaged interplanetary magnetic field from the 6 m sensor (MAG1),
with spacecraft position, per-sample uncertainties, and a quality flag.

The loader:

- Concatenates multiple days, sorts by time, and drops duplicate timestamps
  from regenerated files
- Masks samples where `Quality_flag_10s_data != 1`, and the `-9999.0` fill value
- Converts **GSE → HGI → RTN**, since the L2 product ships GSE and GSM only
  while the analysis code works in RTN

**All coordinate work runs offline**, using astropy's built-in analytic
ephemeris — no Horizons call. This matters for deployment behind a firewall.

---

## Installation

```bash
conda create -n atharv python=3.12 pip
conda activate atharv
pip install -r requirements.txt
python -m ipykernel install --user --name atharv --display-name "Python (atharv)"
```

`ffmpeg` is only needed for MP4 export. GIF export uses Pillow and needs no
external binary. If your system `ffmpeg` lacks an H.264 encoder, the bundled
`imageio-ffmpeg` build is used automatically.

---

## Usage

### Aditya-L1 data

Open **`ATHARV_AL1.ipynb`**, select the `Python (atharv)` kernel, and Run All.
All options live in a single configuration cell:

```python
DATA  = 'L2_AL1_MAG_*.nc'   # a file, a glob, or a folder
EVENT = 'AL1_2026-07-25'    # prefix for output filenames

T_START = None              # None uses the full range in the files
T_MO    = None              # magnetic obstacle start
T_END   = None

FRAME_METHOD    = 'exact'   # or 'approx'
VELOCITY_SOURCE = 'none'    # 'none', 'constant', or 'csv'
VELOCITY_KWARGS = {}

MAX_ARROWS = 600
EXPORT     = 'none'         # 'none', 'gif', 'mp4', or 'both'
```

Nothing is written to disk until `EXPORT` is set. The notebook must stay in the
same directory as `aditya_l1.py`.

To enable Spatial ATHARV, supply a velocity source:

```python
VELOCITY_SOURCE = 'constant'          # uniform radial flow — an approximation
VELOCITY_KWARGS = {'speed_kms': 400}

VELOCITY_SOURCE = 'csv'               # real plasma data, RTN components
VELOCITY_KWARGS = {'path': 'plasma.csv'}   # columns: time, v_r, v_t, v_n
```

Additional sources are registered in `aditya_l1.VELOCITY_SOURCES`; adding one
requires a function and a dictionary entry, and no changes anywhere else.

### Using the module directly

```python
import aditya_l1 as al1

data = al1.load_aditya_l1('L2_AL1_MAG_*.nc')
fig, ax = al1.plot_temporal(data['t_B'], data['B_rtn'])

stem = f"my_event_{data['meta']['span_token']}"       # ..._20260725T000000-20260725T235950
al1.save_rotation(fig, ax, stem, fmt='gif')
```

`save_rotation` renders the animation frames across several processes —
`aditya_l1.DEFAULT_WORKERS` (8) by default, capped at the core count. Pass
`workers=1` for the original serial path, or `workers=0` for every core.
Frames are independent, so the products are identical either way; on an
8-core machine this is about 4× faster.

### Interactive / hosted version

`ATHARV_AL1_app.ipynb` is the same functionality behind an `ipywidgets` control
panel, for browser hosting:

```bash
voila ATHARV_AL1_app.ipynb
```

This needs a front end that renders third-party widget JavaScript. VS Code often
does not, and shows a blank cell — use `ATHARV_AL1.ipynb` there instead.

### Other spacecraft

`ATHARV.ipynb` is the original upstream tool, unmodified. Run it with Voila or
Jupyter and pick a spacecraft from the dropdown.

---

## Caveats

From the Aditya-L1 MAG user manual:

- L2 data is a 10-second average; high-frequency IMF fluctuations are smoothed out
- Invalid samples can survive the quality flag, especially during quiet periods
- Frame conversion depends on SPICE attitude kernels; erroneous or interpolated
  segments can produce inaccurate values
- The instrument captures large-scale structure well, but small-scale features
  may lack the signal-to-noise to be resolved
- Where multiple file versions exist for a date, use the highest

For the reconstruction itself:

- The expansion-corrected method assumes **self-similar expansion**, and becomes
  singular for near-symmetric crossings. The automatic fallback to simple
  remapping is reported in the output.
- A constant assumed velocity cannot capture flow deflection or expansion. Use
  it for orientation only, not for quantitative results.

---

## License

MIT — © 2025 Vivek Menon. See [LICENSE](LICENSE).

Aditya-L1 MAG data is produced by the Magnetometer team and distributed by
ISSDC; consult the mission's data policy before publishing results derived
from it.
