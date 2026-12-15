"""
Assemble a self-contained l1mag.py from solgaleo.py + aditya_l1.py + the CLI.

Extracting the real source rather than re-typing it guarantees the standalone
file behaves identically to the modules it is built from.
"""
import ast
import os
import re

REPO = os.path.dirname(os.path.abspath(__file__))
CLI_SRC = os.path.join(REPO, 'l1mag_cli.py')   # the import-based CLI source
OUT = os.path.join(REPO, 'l1mag.py')              # overwritten in place

SOLGALEO_NEEDED = [
    'interpolate_vector_series',
    'rtn_to_hgi', 'batch_rtn_to_hgi', 'custom_rotate_frame',
    'fit_expansion_parameters', 'reconstruct_mo_positions',
    'reconstruct_ballistic_positions', 'correct_B_ageing',
    'draw_time_plane', 'save_gif',
]


def lines_of(source):
    return source.splitlines(keepends=True)


def segment(source, node):
    """Exact source text of a top-level node, including decorators."""
    start = min([node.lineno] + [d.lineno for d in getattr(node, 'decorator_list', [])]) - 1
    return ''.join(lines_of(source)[start:node.end_lineno])


def extract_named(source, names):
    """Top-level defs/classes with the given names, in file order."""
    tree = ast.parse(source)
    out = []
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in names:
            out.append(segment(source, node))
    return out


def body_without_imports_and_docstring(source, replacements=None):
    """
    Everything at module level except the docstring and module-level imports.

    `replacements` maps a definition name to substitute source text, spliced in
    at the original definition's position. Position matters: module-level
    constants such as VELOCITY_SOURCES reference these functions by name at
    import time, so a replacement appended at the end would be too late.
    """
    replacements = replacements or {}
    tree = ast.parse(source)
    keep = []
    for i, node in enumerate(tree.body):
        if i == 0 and isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant) \
                and isinstance(node.value.value, str):
            continue                                   # module docstring
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            continue                                   # module-level imports
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in replacements:
            keep.append(replacements[node.name])
            continue
        if isinstance(node, ast.If) and getattr(node.test, 'left', None) is not None:
            continue                                   # if __name__ == '__main__'
        keep.append(segment(source, node))
    return keep


# --- pandas-free replacement for _velocity_csv ------------------------------
VELOCITY_CSV = '''
def _velocity_csv(t_target, path=None, time_col='time',
                  columns=('v_r', 'v_t', 'v_n'), **kwargs):
    """
    Read velocity from a CSV with an ISO-8601 time column and RTN components.

    Lets you pair MAG with WIND/DSCOVR/ACE plasma data, or with an ASPEX
    export, without changing any pipeline code.  Uses the standard library
    only, so this script does not depend on pandas.

    Parameters
    ----------
    t_target : sequence of datetime
        Unused here; the caller interpolates onto these.
    path : str
        CSV file path.
    time_col : str, default='time'
    columns : tuple of str, default=('v_r', 'v_t', 'v_n')
    """
    if path is None:
        raise ValueError("source='csv' requires path=...")

    import csv as _csv

    with open(path, newline='') as handle:
        rows = list(_csv.DictReader(handle))

    if not rows:
        raise ValueError(f'{path}: no data rows')

    missing = [c for c in (time_col,) + tuple(columns) if c not in rows[0]]
    if missing:
        raise ValueError(f'{path}: missing column(s) {missing}. '
                         f'Found: {list(rows[0])}')

    times, vectors = [], []
    for row in rows:
        try:
            vector = [float(row[c]) for c in columns]
        except (TypeError, ValueError):
            continue
        if not all(np.isfinite(vector)):
            continue
        times.append(parse_iso(row[time_col]))
        vectors.append(vector)

    if not times:
        raise ValueError(f'{path}: no finite velocity rows')

    return times, np.asarray(vectors, dtype=float)
'''

HEADER = '''#!/usr/bin/env python3
"""
ATHARV for Aditya-L1 MAG Level-2 data — self-contained command-line tool.

This single file needs no other project file. Give someone `l1mag.py` and
`requirements-l1mag.txt` and they can run it.

Usage
-----
    python l1mag.py INPUT_DIR [START] [END]

Examples
--------
    python l1mag.py /data/mag
    python l1mag.py /data/mag 2026-07-25 2026-07-27
    python l1mag.py /data/mag 2026-07-25T22:00 2026-07-26T03:00
    python l1mag.py /data/mag --products temporal,hodogram
    python l1mag.py /data/mag --num-workers 8
    python l1mag.py /data/mag --help

Reads every `L2_AL1_MAG_*.nc` file in INPUT_DIR whose coverage overlaps the
requested interval, merges them into one continuous series, and writes the
requested products to `INPUT_DIR/output/`.

Output filenames carry the interval covered, date and time at both ends:
`L2_AL1_MAG_20250720T000000-20250723T235950_temporal.gif`.

Runs on one core unless `--num-workers` asks for more. Nearly all the time
goes into rendering animation frames, and those are independent, so the
speed-up is close to linear up to the core count.

Only the **temporal** product is produced by default. The others are
implemented and reachable through `--products`; `spatial` additionally needs a
solar wind velocity source, which the magnetometer cannot supply on its own.

Provenance
----------
ATHARV was created by Vivek Menon (https://github.com/vivekmenon42/ATHARV),
MIT License, (c) 2025 Vivek Menon. The physics in the "shared ATHARV routines"
section below is his work, reproduced here so this file can stand alone. The
Aditya-L1 support and this command-line interface are additions.

This file is generated by concatenating `solgaleo.py`, `aditya_l1.py` and the
CLI. Edit those and regenerate rather than editing here, or the versions drift.
"""

import argparse
import csv
import datetime as _dt
import functools
import glob as _glob
import os
import sys
import warnings

import matplotlib
matplotlib.use('Agg')            # headless: no display needed

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np               # noqa: E402
from matplotlib.animation import PillowWriter  # noqa: E402
from PIL import Image            # noqa: E402
from scipy.interpolate import interp1d  # noqa: E402

warnings.filterwarnings('ignore')

'''

BANNER = '''

# ============================================================================
# {title}
# ============================================================================
'''


def main():
    solgaleo = open(os.path.join(REPO, 'solgaleo.py')).read()
    aditya = open(os.path.join(REPO, 'aditya_l1.py')).read()
    cli = open(CLI_SRC).read()

    parts = [HEADER]

    parts.append(BANNER.format(title='SHARED ATHARV ROUTINES (from solgaleo.py, (c) Vivek Menon)'))
    parts.extend(extract_named(solgaleo, SOLGALEO_NEEDED))

    parts.append(BANNER.format(title='ADITYA-L1 MAG SUPPORT (from aditya_l1.py)'))
    parts.extend(body_without_imports_and_docstring(
        aditya, replacements={'_velocity_csv': VELOCITY_CSV}))

    parts.append(BANNER.format(title='COMMAND-LINE INTERFACE'))
    cli_body = body_without_imports_and_docstring(cli)
    parts.extend(cli_body)

    text = '\n'.join(parts)

    # Resolve the cross-module references now that everything is in one file.
    # Match only a real attribute access on the known names, so prose like
    # "solgaleo.py" in a docstring survives intact.
    names = '|'.join(SOLGALEO_NEEDED)
    text = re.sub(rf'\bsolgaleo\.(?={names})', '', text)
    cli_names = '|'.join([
        'DEFAULT_WORKERS',
        'VELOCITY_SOURCES', 'VelocityRequired', '_resolve_paths',
        'file_time_coverage', 'load_aditya_l1', 'parse_iso', 'plot_angle',
        'plot_hodogram', 'plot_spatial', 'plot_temporal', 'remap_spatial',
        'resolve_workers', 'rotation_animation', 'save_animation',
        'save_rotation', 'span_label', 'span_token',
    ])
    text = re.sub(rf'\bal1\.(?={cli_names})', '', text)
    text = re.sub(r'^\s*import solgaleo\n', '', text, flags=re.M)
    text = re.sub(r'^\s*import aditya_l1 as al1.*\n', '', text, flags=re.M)

    text += '''

if __name__ == '__main__':
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print('\\nInterrupted.', file=sys.stderr)
        sys.exit(130)
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f'error: {exc}', file=sys.stderr)
        sys.exit(1)
'''

    ast.parse(text)          # fail loudly rather than write a broken file
    with open(OUT, 'w') as handle:
        handle.write(text)

    print(f'wrote {OUT}: {len(text.splitlines())} lines')


if __name__ == '__main__':
    main()
