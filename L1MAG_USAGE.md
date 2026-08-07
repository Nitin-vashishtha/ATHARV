# `l1mag.py` — commands and expected output

Command-line ATHARV for Aditya-L1 MAG Level-2 data.

**You only need two files:** `l1mag.py` and `requirements-l1mag.txt`.
Nothing else from the project is required.

Every block below is real terminal output, captured from an actual run.

---

## Setup

```bash
mkdir atharv && cd atharv
#   put l1mag.py and requirements-l1mag.txt here
#   put your L2_AL1_MAG_*.nc files in ./data/

python3 -m venv venv
source venv/bin/activate          # Windows: venv\Scripts\activate
pip install -r requirements-l1mag.txt
```

Install takes a couple of minutes; `sunpy` and `astropy` are the large ones.
**This is the only step that needs internet.** The tool itself runs entirely
offline — no CDAWeb, no JPL Horizons.

Verified on Python 3.9 and 3.12, and on numpy 1.26 and 2.5, with identical
numerical results.

---

## Commands

```bash
python l1mag.py data                                     # everything in the folder
python l1mag.py data 2026-07-25 2026-07-27               # a date range
python l1mag.py data 2026-07-25T22:00 2026-07-26T03:00   # a sub-day range
python l1mag.py data --help                              # all options
```

Times are ISO-8601 and both are optional. Omit them to use every sample present.
Give only a start to run from there to the end of the data.

---

## Expected output — a single day, all defaults

```
$ python l1mag.py data 2026-07-26 2026-07-26T23:59:59
```

```
====================================================================
ATHARV — Aditya-L1 Magnetometer
====================================================================
Input    : data
Range    : 2026-07-26 00:00:00 -> 2026-07-26 23:59:59
Products : temporal
Formats  : gif, mp4, csv

  1/3 file(s) overlap the requested range
Reading 1 file(s):
   L2_AL1_MAG_20260726_V00.nc

📂 Aditya-L1 MAG L2: 1 file(s), 8040/8640 samples retained
   Coverage: 2026-07-26 00:00:00 → 2026-07-26 23:59:50 UTC
   Cadence : 10 s
   Dropped : 600 bad/missing/duplicate samples
✂️  Clipped to 8040 samples (2026-07-26 00:00:00 → 2026-07-26 23:59:50)
🧭 Transforming GSE → RTN (exact)...
   Heliocentric distance: 1.0063 AU
🌬️  No velocity source — field-only products available.

Output   : data/output
Basename : L2_AL1_MAG_20260726_V00

[series]
  wrote L2_AL1_MAG_20260726_V00_series.csv

[temporal]
  rendering 90 frames...
✅ Saved optimized GIF: data/output/L2_AL1_MAG_20260726_V00_temporal.gif
✅ Saved: data/output/L2_AL1_MAG_20260726_V00_temporal.mp4

====================================================================
Wrote 3 file(s) to data/output
   L2_AL1_MAG_20260726_V00_series.csv                           594,144 B
   L2_AL1_MAG_20260726_V00_temporal.gif                       5,695,854 B
   L2_AL1_MAG_20260726_V00_temporal.mp4                       2,796,965 B
====================================================================
```

**This run took 209 seconds.** Almost all of it is the 90-frame animation.
See *Rendering faster* below.

Lines worth reading:

| Line | Meaning |
|---|---|
| `1/3 file(s) overlap` | Files outside the requested range are skipped before being read |
| `8040/8640 samples retained` | Samples flagged bad by `Quality_flag_10s_data` were dropped |
| `Transforming GSE → RTN` | The L2 product ships GSE; the analysis works in RTN |
| `Heliocentric distance: 1.0063 AU` | Sanity check — L1 sits ~1% sunward of Earth |
| `No velocity source` | Expected. MAG measures the field only |

---

## Where the output goes

An `output/` folder is created inside the input directory:

```
data/
  L2_AL1_MAG_20260725_V00.nc          <- your input files
  L2_AL1_MAG_20260726_V00.nc
  L2_AL1_MAG_20260727_V00.nc
  output/                              <- created automatically
    L2_AL1_MAG_20260726_V00_series.csv
    L2_AL1_MAG_20260726_V00_temporal.gif
    L2_AL1_MAG_20260726_V00_temporal.mp4
```

| Output | What it is |
|---|---|
| `*_temporal.gif` / `.mp4` | The rotating 3D magnetic field animation |
| `*_series.csv` | The processed series: time, B in GSE and RTN, \|B\|. Quality-filtered and transformed, so it can be re-plotted without rerunning anything |

### File naming

Names follow the input files that actually contributed.

```
one file      ->  L2_AL1_MAG_20260726_V00_temporal.gif
several files ->  L2_AL1_MAG_20260725-20260727_temporal.gif
```

---

## Expected output — several days merged

```
$ python l1mag.py data --formats csv
```

```
Output   : data/output
Basename : L2_AL1_MAG_20260725-20260727

[series]
  wrote L2_AL1_MAG_20260725-20260727_series.csv

====================================================================
Wrote 1 file(s) to data/output
   L2_AL1_MAG_20260725-20260727_series.csv                    1,870,784 B
====================================================================
```

All three days merge into **one continuous series**, and the name collapses to
a dated span.

---

## Expected output — a range crossing a file boundary

```
$ python l1mag.py data 2026-07-25T22:00 2026-07-26T03:00 --formats csv
```

```
Basename : L2_AL1_MAG_20260725-20260726

[series]
  wrote L2_AL1_MAG_20260725-20260726_series.csv

====================================================================
Wrote 1 file(s) to data/output
   L2_AL1_MAG_20260725-20260726_series.csv                      133,220 B
====================================================================
```

Two files are read, joined, and clipped to the requested five hours.

---

## Rendering faster

The default (`--anim-step 4`, 90 frames, 600 arrows) is publication quality and
slow. For a quick look:

```bash
python l1mag.py data 2026-07-26 2026-07-26T23:59:59 \
       --formats gif --anim-step 15 --max-arrows 250
```

```
[temporal]
  rendering 24 frames...
✅ Saved optimized GIF: data/output/L2_AL1_MAG_20260726_V00_temporal.gif

====================================================================
Wrote 1 file(s) to data/output
   L2_AL1_MAG_20260726_V00_temporal.gif                       1,445,305 B
====================================================================
```

**26 seconds instead of 209**, and 1.4 MB instead of 5.7 MB.

| Setting | Effect |
|---|---|
| `--anim-step 15` | 24 frames instead of 90 — the dominant cost |
| `--max-arrows 250` | Fewer arrows per frame; also less cluttered |
| `--formats gif` | Skip the MP4 re-encode |
| `--formats csv` | No rendering at all — data only, a few seconds |

---

## Other products

Only `temporal` is produced by default. The others are available:

```bash
python l1mag.py data --products temporal,hodogram,angle
```

| Product | Output | Needs velocity? |
|---|---|---|
| `temporal` | GIF / MP4 | No |
| `hodogram` | PNG | No |
| `angle` | PNG | No |
| `spatial` | GIF / MP4 | **Yes** |

`hodogram` and `angle` are flat plots, so they are always written as PNG.

### Spatial ATHARV needs solar wind velocity

The magnetometer cannot supply it, so the product is refused rather than
silently producing something wrong:

```
$ python l1mag.py data --products spatial

l1mag.py: error: product "spatial" needs a solar wind velocity, which the
magnetometer does not measure.
  add --velocity-source constant [--velocity-speed 400]
   or --velocity-source csv --velocity-csv plasma.csv
```

Supply one and it runs:

```bash
python l1mag.py data --products spatial --velocity-source constant --velocity-speed 400
python l1mag.py data --products spatial --velocity-source csv --velocity-csv plasma.csv
```

A constant speed is an **approximation, not a measurement** — it cannot capture
flow deflection or CME expansion. Use it for orientation only. The CSV route
expects columns `time, v_r, v_t, v_n` and is the way to pair MAG with real
plasma data from WIND, DSCOVR, ACE, or a future Aditya-L1 plasma payload.

---

## Errors you may see

```
$ python l1mag.py nosuchdir
error: No .nc files found in 'nosuchdir'.

$ python l1mag.py data 2030-01-01 2030-01-02
error: None of the 3 file(s) in 'data' cover 2030-01-01 00:00:00 to 2030-01-02 00:00:00.
```

Exit codes: `0` success, `1` runtime error, `2` bad arguments.

---

## Full option list

```
$ python l1mag.py --help
```

```
usage: l1mag.py [-h] [--products PRODUCTS] [--formats FORMATS]
                [--output-dir OUTPUT_DIR] [--label LABEL] [--mo MO]
                [--frame-method {exact,approx}]
                [--velocity-source {constant,csv,none}]
                [--velocity-speed VELOCITY_SPEED]
                [--velocity-csv VELOCITY_CSV] [--max-arrows MAX_ARROWS]
                [--anim-step ANIM_STEP] [--fps FPS] [--dpi DPI]
                [--no-quality-filter]
                input_dir [start] [end]

positional arguments:
  input_dir             directory holding L2_AL1_MAG_*.nc files
  start                 start time, ISO-8601 (default: earliest available)
  end                   end time, ISO-8601 (default: latest available)

options:
  --products PRODUCTS   comma-separated, from temporal/hodogram/angle/spatial
                        (default: temporal)
  --formats FORMATS     comma-separated, from gif/mp4/png/csv
                        (default: gif,mp4,csv)
  --output-dir OUTPUT_DIR
                        override the default output/ inside the input directory
  --label LABEL         extra text for plot titles
  --mo MO               magnetic obstacle start time, for CME events
  --frame-method {exact,approx}
                        GSE to RTN conversion route (default: exact)
  --no-quality-filter   keep samples flagged bad — for diagnostics only

solar wind velocity (required only for --products spatial):
  --velocity-source {constant,csv,none}
  --velocity-speed VELOCITY_SPEED
  --velocity-csv VELOCITY_CSV

rendering:
  --max-arrows MAX_ARROWS    arrow budget for 3D plots (default: 600)
  --anim-step ANIM_STEP      degrees per animation frame (default: 4)
  --fps FPS                  animation frame rate (default: 20)
  --dpi DPI                  still-image resolution (default: 200)
```

---

## Notes

- **MP4 is optional.** It needs an ffmpeg build with an H.264 encoder. Many
  system builds lack one, so `imageio-ffmpeg` ships a complete static build and
  is used automatically. If it is unavailable, `--formats gif,csv` works with no
  external binary at all.
- **Input data** comes from the
  [ISSDC Pradan portal](https://pradan.issdc.gov.in/al1). Aditya-L1 is not on
  CDAWeb.
- **Credit.** ATHARV was created by
  [Vivek Menon](https://github.com/vivekmenon42/ATHARV), MIT License,
  © 2025 Vivek Menon. See [README_AdityaL1.md](README_AdityaL1.md).
