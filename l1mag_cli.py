#!/usr/bin/env python3
"""
Command-line ATHARV for Aditya-L1 MAG Level-2 data.

Usage
-----
    python l1mag.py INPUT_DIR [START] [END]

Examples
--------
    python l1mag.py /data/mag
    python l1mag.py /data/mag 2026-07-25 2026-07-27
    python l1mag.py /data/mag 2026-07-25T22:00 2026-07-26T03:00
    python l1mag.py /data/mag 2026-07-25 --formats gif,csv
    python l1mag.py /data/mag --num-workers 8

Reads every `L2_AL1_MAG_*.nc` file in INPUT_DIR whose coverage overlaps the
requested interval, merges them into one continuous series, and writes the
requested products to `INPUT_DIR/output/`.

Output filenames carry the interval covered, date and time at both ends:
`L2_AL1_MAG_20250720T000000-20250723T235950_temporal.gif`.

Only the **temporal** product is produced by default.  The other three are
implemented and reachable through `--products`; `spatial` additionally needs a
solar wind velocity source, which the magnetometer cannot supply on its own.

Animation frames are rendered on 8 processes by default (or the core count,
if the machine has fewer).  Pass `--num-workers 1` for the original serial
path.  Nearly all the time goes into rendering those frames, and they are
independent, so the speed-up is close to linear until the fixed costs —
loading, encoding — start to dominate.
"""

import argparse
import csv
import functools
import os
import sys
import warnings

import matplotlib
matplotlib.use('Agg')            # headless: no display needed
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np               # noqa: E402

import aditya_l1 as al1          # noqa: E402

warnings.filterwarnings('ignore')

OUTPUT_DIRNAME = 'output'
DEFAULT_PRODUCTS = ('temporal',)
ALL_PRODUCTS = ('temporal', 'hodogram', 'angle', 'spatial')

#: Products drawn in 3D, and therefore animatable.  The others are flat plots
#: and are always written as PNG regardless of the requested formats.
ANIMATED_PRODUCTS = ('temporal', 'spatial')

DEFAULT_FORMATS = ('gif', 'mp4', 'csv')
ALL_FORMATS = ('gif', 'mp4', 'png', 'csv')


# ============================================================================
# FILE SELECTION AND NAMING
# ============================================================================

def select_files(input_dir, t_start, t_end, verbose=True):
    """
    L2 files in `input_dir` whose time coverage overlaps [t_start, t_end].

    Parameters
    ----------
    input_dir : str
        Directory, single file, or glob.
    t_start, t_end : datetime or None
        None means unbounded on that side.
    verbose : bool

    Returns
    -------
    list of str
        Sorted paths of the contributing files.
    """
    candidates = al1._resolve_paths(input_dir)
    if not candidates:
        raise FileNotFoundError(
            f'No .nc files found in {input_dir!r}.\n'
            'Expected Aditya-L1 MAG Level-2 files named L2_AL1_MAG_YYYYMMDD_VMN.nc'
        )

    if t_start is None and t_end is None:
        return candidates

    selected = []
    for path in candidates:
        try:
            first, last = al1.file_time_coverage(path)
        except Exception as exc:
            print(f'  ! skipping unreadable file {os.path.basename(path)}: {exc}')
            continue
        if t_start is not None and last < t_start:
            continue
        if t_end is not None and first > t_end:
            continue
        selected.append(path)

    if not selected:
        raise ValueError(
            f'None of the {len(candidates)} file(s) in {input_dir!r} cover '
            f'{t_start} to {t_end}.'
        )

    if verbose and len(selected) < len(candidates):
        print(f'  {len(selected)}/{len(candidates)} file(s) overlap the requested range')

    return selected


def output_stem(files, t_first=None, t_last=None):
    """
    Base name for outputs, naming the interval the products actually cover.

    The span carries the time as well as the date at both ends:

        L2_AL1_MAG_20250720T000000-20250723T235950

    A date alone was ambiguous — `python l1mag.py data 2025-07-20T00:00` and
    `... 2025-07-20T06:00` produced the same filenames and silently
    overwrote each other.  With the time in the name they cannot collide.

    Parameters
    ----------
    files : sequence of str
        Contributing input files; used only when no times are supplied.
    t_first, t_last : datetime, optional
        First and last sample loaded.  Omit both to fall back to the dates in
        the input filenames.

    Returns
    -------
    str
    """
    if t_first is not None and t_last is not None:
        return f'L2_AL1_MAG_{al1.span_token(t_first, t_last)}'

    stems = [os.path.splitext(os.path.basename(f))[0] for f in files]
    if len(stems) == 1:
        return stems[0]

    first_date = _date_token(stems[0])
    last_date = _date_token(stems[-1])
    if first_date and last_date:
        return f'L2_AL1_MAG_{first_date}-{last_date}'

    # Unrecognised naming — fall back to something unambiguous
    return f'{stems[0]}-and-{len(stems) - 1}-more'


def _date_token(stem):
    """Extract the YYYYMMDD field from an L2 filename stem, or None."""
    for part in stem.split('_'):
        if len(part) == 8 and part.isdigit():
            return part
    return None


def ensure_output_dir(input_dir, override=None):
    """
    Create and return the directory that outputs are written to.

    Defaults to `output/` inside the input directory, as requested.  If the
    input is a file or glob rather than a directory, its parent is used.

    Parameters
    ----------
    input_dir : str
    override : str, optional

    Returns
    -------
    str
    """
    if override:
        target = override
    else:
        base = input_dir if os.path.isdir(input_dir) else os.path.dirname(input_dir)
        target = os.path.join(base or '.', OUTPUT_DIRNAME)

    try:
        os.makedirs(target, exist_ok=True)
    except OSError as exc:
        raise OSError(
            f'Cannot create output directory {target!r}: {exc}\n'
            'Use --output-dir to write somewhere writable.'
        ) from exc

    return target


# ============================================================================
# PRODUCTS
# ============================================================================

def write_csv(path, data):
    """
    Write the processed series: times, field in GSE and RTN, and |B|.

    This is the data behind the plots — quality-filtered, clipped, and
    transformed — so it can be re-plotted without rerunning the pipeline.
    """
    B_rtn = data['B_rtn']
    B_gse = data['B_gse']
    magnitude = np.linalg.norm(B_rtn, axis=1)

    with open(path, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['time_utc', 'Bx_gse_nT', 'By_gse_nT', 'Bz_gse_nT',
                         'B_R_nT', 'B_T_nT', 'B_N_nT', 'B_mag_nT'])
        for i, timestamp in enumerate(data['t_B']):
            writer.writerow([
                timestamp.strftime('%Y-%m-%dT%H:%M:%S'),
                f'{B_gse[i, 0]:.4f}', f'{B_gse[i, 1]:.4f}', f'{B_gse[i, 2]:.4f}',
                f'{B_rtn[i, 0]:.4f}', f'{B_rtn[i, 1]:.4f}', f'{B_rtn[i, 2]:.4f}',
                f'{magnitude[i]:.4f}',
            ])


def build_figure(product, data, args):
    """
    Draw one product.

    Returns
    -------
    fig, ax
        `ax` is None for flat products, which cannot be animated.
    """
    bounds = {'t_start': args.start, 't_mo': args.mo, 't_end': args.end}
    label = f'Aditya-L1 MAG — {args.label}' if args.label else 'Aditya-L1 MAG'

    if product == 'temporal':
        return al1.plot_temporal(data['t_B'], data['B_rtn'],
                                 title=f'{label} — Temporal ATHARV',
                                 max_points=args.max_arrows, **bounds)

    if product == 'hodogram':
        fig, _ = al1.plot_hodogram(data['t_B'], data['B_rtn'],
                                   title=f'{label} — $B_N$ vs $B_T$', **bounds)
        return fig, None

    if product == 'angle':
        fig, _ = al1.plot_angle(data['t_B'], data['B_rtn'],
                                title=f'{label} — field angle vs time', **bounds)
        return fig, None

    if product == 'spatial':
        remapped = al1.remap_spatial(data, use_expansion_corrected=True, **bounds)
        return al1.plot_spatial(remapped, title=f'{label} — Spatial ATHARV',
                                max_points=args.max_arrows)

    raise ValueError(f'Unknown product {product!r}')


def run_product(product, data, args, out_dir, stem):
    """
    Draw one product and write every requested format for it.

    Returns an empty list without drawing anything when no image format was
    asked for — rendering a figure only to discard it wastes the most
    expensive part of a run.
    """
    written = []

    if not any(f in args.formats for f in ('png', 'gif', 'mp4')):
        return written

    print(f'\n[{product}]')

    workers = al1.resolve_workers(args.num_workers)
    fig, ax = build_figure(product, data, args)
    base = os.path.join(out_dir, f'{stem}_{product}')

    if ax is None:
        # Flat plot — PNG is the only sensible output
        path = f'{base}.png'
        fig.savefig(path, dpi=args.dpi, bbox_inches='tight')
        written.append(path)
        print(f'  wrote {os.path.basename(path)}')
    else:
        if 'png' in args.formats:
            path = f'{base}.png'
            fig.savefig(path, dpi=args.dpi, bbox_inches='tight')
            written.append(path)
            print(f'  wrote {os.path.basename(path)}')

        animation_formats = [f for f in ('gif', 'mp4') if f in args.formats]
        if animation_formats:
            fmt = 'both' if len(animation_formats) == 2 else animation_formats[0]
            frames = 360 // args.anim_step
            print(f'  rendering {frames} frames'
                  + (f' on {workers} workers...' if workers > 1 else '...'))
            written += al1.save_rotation(
                fig, ax, base, fmt=fmt, fps=args.fps, dpi=args.dpi // 2,
                step=args.anim_step, workers=workers,
                # Only used where a worker cannot inherit the parent's figure.
                rebuild=functools.partial(build_figure, product, data, args),
            )

    plt.close(fig)
    return written


# ============================================================================
# COMMAND LINE
# ============================================================================

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog='l1mag.py',
        description='Generate ATHARV visualisations from Aditya-L1 MAG L2 files.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            'examples:\n'
            '  python l1mag.py /data/mag\n'
            '  python l1mag.py /data/mag 2026-07-25 2026-07-27\n'
            '  python l1mag.py /data/mag 2026-07-25T22:00 2026-07-26T03:00\n'
            '  python l1mag.py /data/mag --products temporal,hodogram\n'
            '  python l1mag.py /data/mag --num-workers 8\n'
        ),
    )
    parser.add_argument('input_dir',
                        help='directory holding L2_AL1_MAG_*.nc files')
    parser.add_argument('start', nargs='?', default=None,
                        help='start time, ISO-8601 (default: earliest available)')
    parser.add_argument('end', nargs='?', default=None,
                        help='end time, ISO-8601 (default: latest available)')

    parser.add_argument('--products', default=','.join(DEFAULT_PRODUCTS),
                        help=f'comma-separated, from {"/".join(ALL_PRODUCTS)} '
                             f'(default: {",".join(DEFAULT_PRODUCTS)})')
    parser.add_argument('--formats', default=','.join(DEFAULT_FORMATS),
                        help=f'comma-separated, from {"/".join(ALL_FORMATS)} '
                             f'(default: {",".join(DEFAULT_FORMATS)})')
    parser.add_argument('--output-dir', default=None,
                        help=f'override the default {OUTPUT_DIRNAME}/ '
                             'inside the input directory')
    parser.add_argument('--label', default=None,
                        help='extra text for plot titles')

    parser.add_argument('--mo', default=None,
                        help='magnetic obstacle start time, for CME events')
    parser.add_argument('--frame-method', default='exact', choices=('exact', 'approx'),
                        help='GSE to RTN conversion route (default: exact)')

    velocity = parser.add_argument_group(
        'solar wind velocity (required only for --products spatial)')
    velocity.add_argument('--velocity-source', default='none',
                          choices=sorted(al1.VELOCITY_SOURCES),
                          help='default: none (magnetometer only)')
    velocity.add_argument('--velocity-speed', type=float, default=400.0,
                          help="bulk speed for --velocity-source constant, km/s")
    velocity.add_argument('--velocity-csv', default=None,
                          help='CSV path for --velocity-source csv')

    rendering = parser.add_argument_group('rendering')
    rendering.add_argument('--max-arrows', type=int, default=600,
                           help='arrow budget for 3D plots (default: 600)')
    rendering.add_argument('--anim-step', type=int, default=4,
                           help='degrees per animation frame (default: 4)')
    rendering.add_argument('--fps', type=int, default=20,
                           help='animation frame rate (default: 20)')
    rendering.add_argument('--dpi', type=int, default=200,
                           help='still-image resolution (default: 200)')
    rendering.add_argument('--num-workers', '--nproc', '-j', type=int,
                           default=None, metavar='N',
                           help=f'render animation frames on N processes '
                                f'(default: {al1.DEFAULT_WORKERS}, or the '
                                f'core count if lower; 1 forces the serial '
                                f'path, 0 means every core)')

    parser.add_argument('--no-quality-filter', action='store_true',
                        help='keep samples flagged bad — for diagnostics only')

    args = parser.parse_args(argv)

    args.products = [p.strip() for p in args.products.split(',') if p.strip()]
    args.formats = [f.strip().lower() for f in args.formats.split(',') if f.strip()]

    unknown = [p for p in args.products if p not in ALL_PRODUCTS]
    if unknown:
        parser.error(f'unknown product(s) {unknown}; choose from {list(ALL_PRODUCTS)}')
    unknown = [f for f in args.formats if f not in ALL_FORMATS]
    if unknown:
        parser.error(f'unknown format(s) {unknown}; choose from {list(ALL_FORMATS)}')
    if not args.products:
        parser.error('no products requested')

    try:
        args.start = al1.parse_iso(args.start)
        args.end = al1.parse_iso(args.end)
        args.mo = al1.parse_iso(args.mo)
    except ValueError as exc:
        parser.error(f'could not parse a time: {exc}')

    if args.start and args.end and args.start > args.end:
        parser.error(f'start ({args.start}) is after end ({args.end})')

    if 'spatial' in args.products and args.velocity_source == 'none':
        parser.error(
            'product "spatial" needs a solar wind velocity, which the '
            'magnetometer does not measure.\n'
            '  add --velocity-source constant [--velocity-speed 400]\n'
            '   or --velocity-source csv --velocity-csv plasma.csv'
        )

    return args


def main(argv=None):
    args = parse_args(argv)

    workers = al1.resolve_workers(args.num_workers)

    print('=' * 68)
    print('ATHARV — Aditya-L1 Magnetometer')
    print('=' * 68)
    print(f'Input    : {args.input_dir}')
    print(f'Range    : {args.start or "(earliest)"} -> {args.end or "(latest)"}')
    print(f'Products : {", ".join(args.products)}')
    print(f'Formats  : {", ".join(args.formats)}')
    print(f'Workers  : {workers}'
          + (' (serial)' if workers == 1 else '')
          + ('' if args.num_workers is not None else ' (default)'))
    print()

    files = select_files(args.input_dir, args.start, args.end)
    print(f'Reading {len(files)} file(s):')
    for path in files:
        print(f'   {os.path.basename(path)}')
    print()

    velocity_kwargs = {}
    if args.velocity_source == 'constant':
        velocity_kwargs = {'speed_kms': args.velocity_speed}
    elif args.velocity_source == 'csv':
        if not args.velocity_csv:
            raise SystemExit('error: --velocity-source csv needs --velocity-csv PATH')
        velocity_kwargs = {'path': args.velocity_csv}

    data = al1.load_aditya_l1(
        files,
        t_start=args.start, t_end=args.end,
        frame_method=args.frame_method,
        velocity_source=args.velocity_source,
        velocity_kwargs=velocity_kwargs,
        apply_quality_flag=not args.no_quality_filter,
    )

    out_dir = ensure_output_dir(args.input_dir, args.output_dir)
    t_first, t_last = data['meta']['coverage']
    stem = output_stem(files, t_first, t_last)
    print(f'\nOutput   : {out_dir}')
    print(f'Covering : {data["meta"]["span_label"]}')
    print(f'Basename : {stem}')

    written = []
    if 'csv' in args.formats:
        path = os.path.join(out_dir, f'{stem}_series.csv')
        write_csv(path, data)
        written.append(path)
        print(f'\n[series]\n  wrote {os.path.basename(path)}')

    for product in args.products:
        try:
            written += run_product(product, data, args, out_dir, stem)
        except al1.VelocityRequired as exc:
            print(f'  skipped: {exc}')

    print('\n' + '=' * 68)
    if written:
        print(f'Wrote {len(written)} file(s) to {out_dir}')
        for path in written:
            print(f'   {os.path.basename(path):55s} {os.path.getsize(path):>12,} B')
    else:
        print('No files written.')
    print('=' * 68)
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print('\nInterrupted.', file=sys.stderr)
        sys.exit(130)
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f'error: {exc}', file=sys.stderr)
        sys.exit(1)
