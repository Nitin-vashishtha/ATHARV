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
python l1mag.py data --num-workers 16                    # more cores
python l1mag.py data --num-workers 1                     # one core, serial
python l1mag.py data --help                              # all options
```

Times are ISO-8601 and both are optional. Omit them to use every sample present.
Give only a start to run from there to the end of the data.

**Frames are rendered on 8 processes by default** (or fewer, on a machine with
fewer cores). See *Rendering in parallel* below.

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
Workers  : 8 (default)

  1/7 file(s) overlap the requested range
Reading 1 file(s):
   L2_AL1_MAG_20260726_V00.nc

📂 Aditya-L1 MAG L2: 1 file(s), 8639/8640 samples retained
   Coverage: 2026-07-26 00:00:10 → 2026-07-26 23:59:50 UTC
   Cadence : 10 s
   Dropped : 1 bad/missing/duplicate samples
✂️  Clipped to 8639 samples (2026-07-26 00:00:10 → 2026-07-26 23:59:50)
🧭 Transforming GSE → RTN (exact)...
   Heliocentric distance: 1.0062 AU
🌬️  No velocity source — field-only products available.

Output   : data/output
Covering : 2026-07-26 00:00:10 → 2026-07-26 23:59:50 UTC (23.99 hours)
Basename : L2_AL1_MAG_20260726T000010-20260726T235950

[series]
  wrote L2_AL1_MAG_20260726T000010-20260726T235950_series.csv

[temporal]
  rendering 90 frames on 8 workers...
✅ Saved optimized GIF: data/output/L2_AL1_MAG_20260726T000010-20260726T235950_temporal.gif
✅ Saved: data/output/L2_AL1_MAG_20260726T000010-20260726T235950_temporal.mp4

====================================================================
Wrote 3 file(s) to data/output
   L2_AL1_MAG_20260726T000010-20260726T235950_series.csv        638,136 B
   L2_AL1_MAG_20260726T000010-20260726T235950_temporal.gif    5,887,141 B
   L2_AL1_MAG_20260726T000010-20260726T235950_temporal.mp4    2,794,976 B
====================================================================
```

**This run took 52 seconds.** Almost all of it is the 90-frame animation.
The identical command with `--num-workers 1` took **241 seconds** in the same
session — see *Rendering in parallel*, and *Rendering faster* for settings
that cut the work itself rather than spreading it.

Lines worth reading:

| Line | Meaning |
|---|---|
| `1/7 file(s) overlap` | Files outside the requested range are skipped before being read |
| `Workers  : 8 (default)` | No `--num-workers` given, so the default was used; `(default)` disappears when you pass one |
| `8639/8640 samples retained` | Samples flagged bad by `Quality_flag_10s_data` were dropped |
| `Transforming GSE → RTN` | The L2 product ships GSE; the analysis works in RTN |
| `Heliocentric distance: 1.0062 AU` | Sanity check — L1 sits ~1% sunward of Earth |
| `Covering` | The interval the products really span — this is what the filenames are built from |
| `No velocity source` | Expected. MAG measures the field only |

---

## Where the output goes

An `output/` folder is created inside the input directory:

```
data/
  L2_AL1_MAG_20260724_V00.nc          <- your input files
  L2_AL1_MAG_20260725_V00.nc
  L2_AL1_MAG_20260726_V00.nc
  output/                              <- created automatically
    L2_AL1_MAG_20260726T000010-20260726T235950_series.csv
    L2_AL1_MAG_20260726T000010-20260726T235950_temporal.gif
    L2_AL1_MAG_20260726T000010-20260726T235950_temporal.mp4
```

| Output | What it is |
|---|---|
| `*_temporal.gif` / `.mp4` | The rotating 3D magnetic field animation |
| `*_series.csv` | The processed series: time, B in GSE and RTN, \|B\|. Quality-filtered and transformed, so it can be re-plotted without rerunning anything |

### File naming

Names carry the interval the products actually cover — **date and time, at
both ends**, in UTC:

```
L2_AL1_MAG_20260726T000000-20260726T235950_temporal.gif
           └── first sample ──┘ └── last sample ──┘
```

The times come from the data, not from what you asked for, so the name says
what is really in the file. Because the time is there, two runs over
different parts of the same day produce different names and cannot overwrite
each other — with dates alone they did.

Every figure also prints the same interval in its top-left corner, so a plot
lifted out of the folder still carries its own provenance.

---

## Expected output — several days merged

```
$ python l1mag.py data --formats csv
```

```
Reading 7 file(s):
   L2_AL1_MAG_20250720_V00.nc
   ...
   L2_AL1_MAG_20260726_V00.nc

📂 Aditya-L1 MAG L2: 7 file(s), 56156/56161 samples retained
   Coverage: 2025-07-20 00:00:10 → 2026-07-26 23:59:50 UTC

Output   : data/output
Covering : 2025-07-20 00:00:10 → 2026-07-26 23:59:50 UTC (372.00 days)
Basename : L2_AL1_MAG_20250720T000010-20260726T235950

[series]
  wrote L2_AL1_MAG_20250720T000010-20260726T235950_series.csv

====================================================================
Wrote 1 file(s) to data/output
   L2_AL1_MAG_20250720T000010-20260726T235950_series.csv      4,157,397 B
====================================================================
```

Every file merges into **one continuous series**, and the name spans from the
first sample to the last. Gaps between files are not filled in — the series
simply jumps, so check `Covering` against what you expected.

---

## Expected output — a range crossing a file boundary

```
$ python l1mag.py data 2026-07-25T22:00 2026-07-26T03:00 --formats csv
```

```
  2/7 file(s) overlap the requested range
Reading 2 file(s):
   L2_AL1_MAG_20260725_V00.nc
   L2_AL1_MAG_20260726_V00.nc

✂️  Clipped to 1800 samples (2026-07-25 22:00:00 → 2026-07-26 03:00:00)

Output   : data/output
Covering : 2026-07-25 22:00:00 → 2026-07-26 03:00:00 UTC (5.00 hours)
Basename : L2_AL1_MAG_20260725T220000-20260726T030000

[series]
  wrote L2_AL1_MAG_20260725T220000-20260726T030000_series.csv

====================================================================
Wrote 1 file(s) to data/output
   L2_AL1_MAG_20260725T220000-20260726T030000_series.csv        132,764 B
====================================================================
```

Two files are read, joined, and clipped to the requested five hours. The name
says exactly that — this is the case dates alone could not express.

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
  rendering 24 frames on 8 workers...
✅ Saved optimized GIF: data/output/L2_AL1_MAG_20260726T000010-20260726T235950_temporal.gif

====================================================================
Wrote 1 file(s) to data/output
   L2_AL1_MAG_20260726T000010-20260726T235950_temporal.gif    1,539,313 B
====================================================================
```

**10 seconds instead of 52**, and 1.5 MB instead of 5.9 MB. This is a
different trade from `--num-workers`: fewer, coarser frames rather than the
same frames drawn faster. The two combine, and here both are in play.

| Setting | Effect |
|---|---|
| `--anim-step 15` | 24 frames instead of 90 — the dominant cost |
| `--max-arrows 250` | Fewer arrows per frame; also less cluttered |
| `--formats gif` | Skip the MP4 re-encode |
| `--formats csv` | No rendering at all — data only, a few seconds |

---

## Rendering in parallel

Every frame of the rotation is drawn independently of every other, so they can
be rendered at the same time on different cores. `--num-workers N` (also
spelled `--nproc` or `-j`) sets how many.

**This is on by default**: with no `--num-workers`, the tool uses 8 processes,
or the core count if the machine has fewer. The header line says which:

```
Workers  : 8 (default)
...
[temporal]
  rendering 90 frames on 8 workers...
```

To go back to one core — for a shared machine, a container with a CPU quota,
or to compare against an older run:

```bash
python l1mag.py data 2026-07-26 2026-07-26T23:59:59 --num-workers 1
```

```
Workers  : 1 (serial)
[temporal]
  rendering 90 frames...
```

`--num-workers 1` is the original serial code path, not a one-worker pool.

### Measured

Four days of 10 s data (34 559 samples), default rendering settings — 90
frames for the GIF plus 90 at double resolution for the MP4 — run back to
back on an idle 8-core machine:

| `--num-workers` | Wall clock | Speed-up | Time saved | CPU used |
|---|---|---|---|---|
| `1` (serial) | 206.4 s | 1.00× | — | 110% |
| `2` | 84.6 s | 2.44× | 2 min 02 s | 211% |
| `4` | 55.8 s | 3.70× | 2 min 31 s | 340% |
| **`8`** *(the default)* | **47.7 s** | **4.33×** | **2 min 39 s** | 563% |
| `16` | 51.6 s | 4.00× | 2 min 35 s | 565% |

A 3½-minute run becomes a 48-second one. `16` on 8 cores is slightly *slower*
than `8` — there is nothing left to overlap, only processes competing. That
is why 8 is the default rather than "all cores, always".

### Why not 8× on 8 cores

About 45 s of the run is work that cannot be spread out: reading and
transforming the data (~7 s), building the figure once, and the final GIF
assembly and H.264 encode. Only the frame rendering parallelises, so the
ceiling here is roughly 4.5×, and 8 workers already reach 4.3× of it.

`--num-workers 0` asks for every core the machine reports. The default of 8
is capped at the core count, so a 4-core machine quietly uses 4 — but an
explicit number is taken literally, however large.

### If you are running several jobs at once

The worker count is per run, not per machine. Two simultaneous default runs
on an 8-core box ask for 16 processes and both get slower. When several runs
share a machine — a batch script, or a web service handling requests — give
each one `--num-workers $((cores / jobs))`.

### The output is the same either way

Verified against a serial run of the same command: the GIF is pixel-identical
frame by frame, the MP4 decodes bit-identically (PSNR = ∞), and the CSV and
PNG are byte-identical. Memory cost is about 250 MB above the serial run,
regardless of worker count — the workers inherit the drawn figure rather than
each building their own.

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
error: None of the 7 file(s) in 'data' cover 2030-01-01 00:00:00 to 2030-01-02 00:00:00.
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
                [--num-workers N] [--no-quality-filter]
                input_dir [start] [end]

positional arguments:
  input_dir             directory holding L2_AL1_MAG_*.nc files
  start                 start time, ISO-8601 (default: earliest available)
  end                   end time, ISO-8601 (default: latest available)

options:
  --products PRODUCTS   comma-separated, from temporal/hodogram/angle/spatial
                        (default: temporal)
  --formats FORMATS     comma-separated, from gif/mp4/png/csv (default:
                        gif,mp4,csv)
  --output-dir OUTPUT_DIR
                        override the default output/ inside the input
                        directory
  --label LABEL         extra text for plot titles
  --mo MO               magnetic obstacle start time, for CME events
  --frame-method {exact,approx}
                        GSE to RTN conversion route (default: exact)
  --no-quality-filter   keep samples flagged bad — for diagnostics only

solar wind velocity (required only for --products spatial):
  --velocity-source {constant,csv,none}
                        default: none (magnetometer only)
  --velocity-speed VELOCITY_SPEED
                        bulk speed for --velocity-source constant, km/s
  --velocity-csv VELOCITY_CSV
                        CSV path for --velocity-source csv

rendering:
  --max-arrows MAX_ARROWS
                        arrow budget for 3D plots (default: 600)
  --anim-step ANIM_STEP
                        degrees per animation frame (default: 4)
  --fps FPS             animation frame rate (default: 20)
  --dpi DPI             still-image resolution (default: 200)
  --num-workers N, --nproc N, -j N
                        render animation frames on N processes (default: 1,
                        fully serial; 0 means every core this machine has)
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
