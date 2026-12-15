"""
Aditya-L1 Magnetometer (MAG) support for ATHARV.

This module adapts locally-downloaded Aditya-L1 MAG Level-2 netCDF files
(from ISSDC Pradan) into the arrays that the existing ATHARV pipeline in
`solgaleo.py` expects.

It provides:
- Reading and concatenating L2 netCDF files, with quality/fill masking
- Offline GSE -> HGI -> RTN transformation (no network calls)
- A pluggable solar-wind velocity interface, so the velocity-dependent
  products can be switched on later without touching this loader

Design notes
------------
The MAG L2 product carries the field in GSE and GSM only, despite what the
file's own `summary` attribute claims.  Everything downstream in ATHARV
assumes RTN, so the conversion happens here.

MAG measures the magnetic field only.  Products that need the solar wind
bulk velocity (see `PRODUCT_REQUIREMENTS`) stay unavailable until a plasma
source is plugged into `load_velocity`.
"""

import datetime as _dt
import glob as _glob
import os
import warnings

import numpy as np

# ============================================================================
# CONSTANTS
# ============================================================================

FILL_VALUE = -9999.0

#: Which ATHARV products can be produced from magnetic field alone.
PRODUCT_REQUIREMENTS = {
    'temporal': {'needs_velocity': False},
    'hodogram': {'needs_velocity': False},
    'angle':    {'needs_velocity': False},
    'spatial':  {'needs_velocity': True},
}

#: Variables read out of the L2 netCDF, grouped by role.
_B_GSE_VARS = ('Bx_gse', 'By_gse', 'Bz_gse')
_B_GSM_VARS = ('Bx_gsm', 'By_gsm', 'Bz_gsm')
_B_ERR_VARS = ('Bx_gse_error', 'By_gse_error', 'Bz_gse_error')
_POS_GSE_VARS = ('x_gse', 'y_gse', 'z_gse')
_QUALITY_VAR = 'Quality_flag_10s_data'


# ============================================================================
# LEVEL-2 FILE READING
# ============================================================================

def _open_dataset(path):
    """Open a netCDF4 file, with a clear error if the backend is missing."""
    try:
        import netCDF4
    except ImportError as exc:
        raise ImportError(
            "Reading Aditya-L1 MAG L2 files needs the 'netCDF4' package.\n"
            "    pip install netCDF4"
        ) from exc
    return netCDF4.Dataset(path)


def _var(dataset, name):
    """Read a variable as a plain float64 ndarray with fill values as NaN."""
    raw = np.asarray(dataset[name][:], dtype=float)
    raw[raw == FILL_VALUE] = np.nan
    return raw


def read_l2_file(path):
    """
    Read a single Aditya-L1 MAG Level-2 netCDF file.

    Parameters
    ----------
    path : str
        Path to an `L2_AL1_MAG_YYYYMMDD_VMN.nc` file.

    Returns
    -------
    dict
        Keys: 'time' (Unix seconds), 'B_gse', 'B_gsm', 'B_err_gse',
        'r_gse' (km), 'quality', 'attrs'.
    """
    dataset = _open_dataset(path)
    try:
        available = set(dataset.variables)

        def stack(names):
            if not available.issuperset(names):
                return None
            return np.column_stack([_var(dataset, n) for n in names])

        record = {
            'time': np.asarray(dataset['time'][:], dtype=float),
            'B_gse': stack(_B_GSE_VARS),
            'B_gsm': stack(_B_GSM_VARS),
            'B_err_gse': stack(_B_ERR_VARS),
            'r_gse': stack(_POS_GSE_VARS),
            'quality': (_var(dataset, _QUALITY_VAR)
                        if _QUALITY_VAR in available else None),
            'attrs': {a: dataset.getncattr(a) for a in dataset.ncattrs()},
        }
    finally:
        dataset.close()

    if record['B_gse'] is None:
        raise ValueError(f"{path}: no GSE field variables found — not a MAG L2 file?")

    return record


#: Workers used when the caller does not say.  Eight is where the measured
#: speed-up flattens out on this hardware (4.3x; more only adds contention).
DEFAULT_WORKERS = 8


def resolve_workers(requested):
    """
    Turn a user-supplied worker count into a concrete number of processes.

    Parameters
    ----------
    requested : int or None
        None -> `DEFAULT_WORKERS`, capped at the machine's core count so a
        smaller box does not end up oversubscribed by a default nobody
        chose.  0 or negative -> every core.  Anything else is taken
        literally, including counts above the core count, because an
        explicit request is a deliberate one.

    Returns
    -------
    int
        Worker count, at least 1.  Pass 1 for the serial path.
    """
    cores = os.cpu_count() or 1
    if requested is None:
        return max(1, min(DEFAULT_WORKERS, cores))
    requested = int(requested)
    if requested <= 0:
        return cores
    return requested


def load_mag_l2(paths, apply_quality_flag=True, drop_incomplete=True,
                verbose=True):
    """
    Load and concatenate one or more MAG Level-2 files into a single series.

    Parameters
    ----------
    paths : str or sequence of str
        A file path, a glob pattern (e.g. 'data/L2_AL1_MAG_*.nc'), a
        directory, or a list of any of these.
    apply_quality_flag : bool, default=True
        Drop samples whose `Quality_flag_10s_data` is not 1.
    drop_incomplete : bool, default=True
        Drop samples with any non-finite field or position component.
    verbose : bool, default=True
        Print a short loading summary.

    Returns
    -------
    dict
        't'         : list of naive UTC datetimes, sorted, de-duplicated
        'B_gse'     : ndarray (N, 3), nT
        'B_gsm'     : ndarray (N, 3) or None, nT
        'B_err_gse' : ndarray (N, 3) or None, nT
        'r_gse'     : ndarray (N, 3), km
        'quality'   : ndarray (N,) or None
        'files'     : list of files that were read
    """
    files = _resolve_paths(paths)
    if not files:
        raise FileNotFoundError(f"No Aditya-L1 MAG L2 files matched: {paths!r}")

    # Read serially even when the caller has workers to spare.  netCDF4 sits
    # on an HDF5 that is not built thread-safe here: reading four files on a
    # ThreadPool killed the process with SIGBUS before it printed a line.
    # It costs nothing to give up — the whole read is well under a second,
    # against minutes of rendering.
    records = [read_l2_file(f) for f in files]

    def concat(key):
        parts = [r[key] for r in records]
        if any(p is None for p in parts):
            return None
        return np.concatenate(parts, axis=0)

    time = np.concatenate([r['time'] for r in records])
    B_gse = concat('B_gse')
    B_gsm = concat('B_gsm')
    B_err = concat('B_err_gse')
    r_gse = concat('r_gse')
    quality = concat('quality')

    # Sort by time and drop duplicate timestamps (overlapping/regenerated files)
    order = np.argsort(time, kind='stable')
    time = time[order]
    _, unique_idx = np.unique(time, return_index=True)
    keep = np.zeros(len(time), dtype=bool)
    keep[unique_idx] = True

    n_raw = len(time)

    if apply_quality_flag and quality is not None:
        keep &= (quality[order] == 1)
    if drop_incomplete:
        keep &= np.isfinite(B_gse[order]).all(axis=1)
        if r_gse is not None:
            keep &= np.isfinite(r_gse[order]).all(axis=1)

    def take(array):
        return None if array is None else array[order][keep]

    result = {
        't': [_dt.datetime(1970, 1, 1) + _dt.timedelta(seconds=float(s))
              for s in time[keep]],
        'B_gse': take(B_gse),
        'B_gsm': take(B_gsm),
        'B_err_gse': take(B_err),
        'r_gse': take(r_gse),
        'quality': take(quality),
        'files': files,
    }

    if verbose:
        n_kept = len(result['t'])
        print(f"📂 Aditya-L1 MAG L2: {len(files)} file(s), "
              f"{n_kept}/{n_raw} samples retained")
        if n_kept:
            print(f"   Coverage: {result['t'][0]} → {result['t'][-1]} UTC")
            cadence = np.median(np.diff(time[keep])) if n_kept > 1 else float('nan')
            print(f"   Cadence : {cadence:.0f} s")
        if n_kept < n_raw:
            print(f"   Dropped : {n_raw - n_kept} bad/missing/duplicate samples")

    if not result['t']:
        raise ValueError("All samples were rejected by the quality filter.")

    return result


def file_time_coverage(path):
    """
    First and last timestamp in an L2 file, without reading the bulk data.

    Lets a caller skip files that fall outside a requested interval.  An ISSDC
    archive holds one file per day, so plotting a single hour out of a year
    should not mean reading 365 files.

    Parameters
    ----------
    path : str

    Returns
    -------
    tuple of datetime
        (first, last) as naive UTC datetimes.
    """
    dataset = _open_dataset(path)
    try:
        first = float(dataset['time'][0])
        last = float(dataset['time'][-1])
    finally:
        dataset.close()
    return (_UNIX_EPOCH + _dt.timedelta(seconds=first),
            _UNIX_EPOCH + _dt.timedelta(seconds=last))


def _resolve_paths(paths):
    """Expand a path / glob / directory / list into a sorted list of files."""
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]

    found = []
    for entry in paths:
        entry = os.fspath(entry)
        if os.path.isdir(entry):
            found.extend(_glob.glob(os.path.join(entry, '*.nc')))
        elif any(ch in entry for ch in '*?['):
            found.extend(_glob.glob(entry))
        elif os.path.exists(entry):
            found.append(entry)
    return sorted(set(found))


# ============================================================================
# COORDINATE TRANSFORMATIONS  (GSE -> HGI -> RTN)
# ============================================================================
#
# The MAG L2 product is in GSE.  ATHARV works in RTN and HGI.  Two routes
# are offered:
#
#   'exact'  — uses sunpy/astropy frame machinery with astropy's built-in
#              analytic ephemeris.  Runs entirely offline.  Accounts for the
#              7.25 deg tilt between the ecliptic and the solar equator, and
#              for the spacecraft's offset from the Sun-Earth line.
#
#   'approx' — the standard near-Earth identity  R = -X, T = -Y, N = +Z.
#              Needs no sunpy at all.  Good to ~7 deg; useful as a fallback
#              and for constrained deployment environments.
# ============================================================================

def gse_to_hgi_frame(times, n_knots=None):
    """
    The affine GSE -> HGI transform: Earth's heliocentric offset and a rotation.

    GSE and HGI differ by a translation (the origin moves from Earth's centre
    to the Sun's) plus a rotation, both functions of time only.  Evaluating
    them is the expensive part, and both vary smoothly — GSE rotates about
    1 deg/day — so they are computed on a coarse grid and interpolated.  That
    turns an 8640-point transform into a ~50-point one.

    Runs entirely offline on astropy's built-in analytic ephemeris.

    Parameters
    ----------
    times : sequence of datetime
        Times at which the transform is required.
    n_knots : int, optional
        Number of exact evaluations. Defaults to roughly one per 30 minutes
        of coverage (minimum 2, maximum 200).

    Returns
    -------
    origin : ndarray, shape (N, 3)
        HGI position of the GSE origin (i.e. Earth), km.
    matrices : ndarray, shape (N, 3, 3)
        Matrices `M` such that `v_hgi = M @ v_gse`.
    """
    import astropy.units as u
    from astropy.coordinates import CartesianRepresentation
    from astropy.time import Time
    from sunpy.coordinates import GeocentricSolarEcliptic, HeliocentricInertial

    epochs = _to_epoch(times)

    if n_knots is None:
        span_half_hours = (epochs[-1] - epochs[0]) / 1800.0
        n_knots = int(np.clip(np.ceil(span_half_hours) + 1, 2, 200))
    n_knots = min(n_knots, len(epochs))

    knot_epochs = np.linspace(epochs[0], epochs[-1], n_knots)
    knot_times = Time([_dt.datetime(1970, 1, 1) + _dt.timedelta(seconds=float(s))
                       for s in knot_epochs], scale='utc')

    # Probe length: large enough that differencing two ~1e8 km positions keeps
    # plenty of significant figures, small enough to stay a local rotation.
    probe_km = 1.0e6
    zeros = np.zeros(n_knots)

    def to_hgi(x, y, z):
        rep = CartesianRepresentation(x * u.km, y * u.km, z * u.km)
        frame = GeocentricSolarEcliptic(rep, obstime=knot_times)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            out = frame.transform_to(HeliocentricInertial(obstime=knot_times))
        return out.cartesian.xyz.to(u.km).value  # shape (3, n_knots)

    knot_origin = to_hgi(zeros, zeros, zeros)
    axes = []
    for axis in range(3):
        offset = [zeros, zeros, zeros]
        offset[axis] = np.full(n_knots, probe_km)
        axes.append((to_hgi(*offset) - knot_origin) / probe_km)

    # Columns of M are the GSE basis vectors expressed in HGI
    knot_matrices = np.stack(axes, axis=-1).transpose(1, 0, 2)  # (n_knots, 3, 3)

    if n_knots == len(epochs) and np.allclose(knot_epochs, epochs):
        return knot_origin.T, _orthonormalise(knot_matrices)

    origin = np.column_stack([np.interp(epochs, knot_epochs, knot_origin[i])
                              for i in range(3)])
    matrices = np.empty((len(epochs), 3, 3))
    for i in range(3):
        for j in range(3):
            matrices[:, i, j] = np.interp(epochs, knot_epochs,
                                          knot_matrices[:, i, j])

    return origin, _orthonormalise(matrices)


def gse_to_hgi_rotation(times, n_knots=None):
    """
    Rotation matrices taking GSE vector components into HGI components.

    Thin wrapper over `gse_to_hgi_frame` for callers that only need the
    rotation.

    Returns
    -------
    ndarray, shape (N, 3, 3)
        Matrices `M` such that `v_hgi = M @ v_gse`.
    """
    return gse_to_hgi_frame(times, n_knots=n_knots)[1]


def _orthonormalise(matrices):
    """Snap near-rotation matrices back onto SO(3) via SVD."""
    u_mat, _, vt_mat = np.linalg.svd(matrices)
    return u_mat @ vt_mat


_UNIX_EPOCH = _dt.datetime(1970, 1, 1)


def _as_utc_naive(times):
    """Convert to UTC and strip tzinfo, so datetime arithmetic stays consistent."""
    out = []
    for t in times:
        if getattr(t, 'tzinfo', None) is not None:
            t = t.astimezone(_dt.timezone.utc).replace(tzinfo=None)
        out.append(t)
    return out


def _to_epoch(times):
    """
    Seconds since the Unix epoch, treating naive datetimes as UTC.

    Deliberately avoids `datetime.timestamp()`, which interprets a naive
    datetime in the machine's *local* zone.  Spacecraft data is UTC, and on
    an IST machine that silently shifts every epoch by 5.5 hours — enough to
    move Earth ~6e5 km along its orbit and corrupt the frame transform.
    """
    return np.array([(t - _UNIX_EPOCH).total_seconds()
                     for t in _as_utc_naive(times)], dtype=float)


def parse_iso(text):
    """
    Parse an ISO-8601 string into a naive UTC datetime; pass through None.

    Accepts a trailing 'Z' and an already-parsed datetime, so notebook config
    cells can write either `None`, `'2026-07-25T02:00:00'`, or a datetime.

    Parameters
    ----------
    text : str, datetime, or None

    Returns
    -------
    datetime or None
    """
    if text is None:
        return None
    if isinstance(text, _dt.datetime):
        return _as_utc_naive([text])[0]

    cleaned = str(text).strip()
    if not cleaned:
        return None
    return _as_utc_naive([_dt.datetime.fromisoformat(
        cleaned.replace('Z', '+00:00'))])[0]


#: Compact, filename-safe stamp: date *and* time, to the second.
TIME_TOKEN_FORMAT = '%Y%m%dT%H%M%S'

#: Human-readable stamp for plot titles and console output.
TIME_LABEL_FORMAT = '%Y-%m-%d %H:%M:%S'


def span_token(t_first, t_last):
    """
    Filename token naming the interval an output product covers.

    A date alone is ambiguous as soon as anyone asks for part of a day —
    two runs over the same file would overwrite each other's outputs — so
    the token carries the time as well as the date, at both ends:

        20250720T000000-20250723T235950

    Parameters
    ----------
    t_first, t_last : datetime
        First and last sample actually plotted (not the requested bounds,
        which may extend past the data).

    Returns
    -------
    str
    """
    first, last = _as_utc_naive([t_first, t_last])
    return (f'{first.strftime(TIME_TOKEN_FORMAT)}-'
            f'{last.strftime(TIME_TOKEN_FORMAT)}')


def span_label(t_first, t_last):
    """
    Human-readable version of `span_token`, for titles and log lines.

        2025-07-20 00:00:00 → 2025-07-23 23:59:50 UTC (4.00 days)

    Parameters
    ----------
    t_first, t_last : datetime

    Returns
    -------
    str
    """
    first, last = _as_utc_naive([t_first, t_last])
    hours = (last - first).total_seconds() / 3600.0
    duration = (f'{hours / 24:.2f} days' if hours >= 48 else
                f'{hours:.2f} hours' if hours >= 1 else
                f'{hours * 60:.1f} minutes')
    return (f'{first.strftime(TIME_LABEL_FORMAT)} → '
            f'{last.strftime(TIME_LABEL_FORMAT)} UTC ({duration})')


def gse_positions_to_hgi(times, r_gse_km):
    """
    Convert geocentric GSE positions to heliocentric HGI positions.

    Unlike vectors, positions carry the translation as well as the rotation,
    so both halves of the affine transform are applied.

    Parameters
    ----------
    times : sequence of datetime
    r_gse_km : ndarray, shape (N, 3)
        Spacecraft position in GSE, km.

    Returns
    -------
    ndarray, shape (N, 3)
        Position in HGI, km.
    """
    r_gse_km = np.asarray(r_gse_km, dtype=float)
    origin, matrices = gse_to_hgi_frame(times)
    return origin + np.einsum('nij,nj->ni', matrices, r_gse_km)


def hgi_to_rtn(vectors_hgi, r_hgi):
    """
    Project HGI vectors onto the local RTN basis.

    This is the exact inverse of `solgaleo.rtn_to_hgi`, applied elementwise
    along a trajectory.

    Parameters
    ----------
    vectors_hgi : ndarray, shape (N, 3)
    r_hgi : ndarray, shape (N, 3)
        Spacecraft position in HGI (defines the basis at each sample).

    Returns
    -------
    ndarray, shape (N, 3)
        Components [v_R, v_T, v_N].
    """
    vectors_hgi = np.asarray(vectors_hgi, dtype=float)
    r_hgi = np.asarray(r_hgi, dtype=float)

    R_hat = r_hgi / np.linalg.norm(r_hgi, axis=1, keepdims=True)

    omega_sun = np.array([0.0, 0.0, 1.0])
    T_hat = np.cross(np.broadcast_to(omega_sun, R_hat.shape), R_hat)
    T_hat /= np.linalg.norm(T_hat, axis=1, keepdims=True)

    N_hat = np.cross(R_hat, T_hat)

    return np.stack([
        np.einsum('ij,ij->i', vectors_hgi, R_hat),
        np.einsum('ij,ij->i', vectors_hgi, T_hat),
        np.einsum('ij,ij->i', vectors_hgi, N_hat),
    ], axis=1)


def gse_to_rtn_approx(vectors_gse):
    """
    Near-Earth approximation  R = -X_gse, T = -Y_gse, N = +Z_gse.

    Valid because at L1 the Sun-spacecraft line is within ~0.6 deg of the
    Sun-Earth line.  The residual error is dominated by the 7.25 deg tilt
    between the ecliptic and the solar equator, which this ignores.

    Parameters
    ----------
    vectors_gse : ndarray, shape (N, 3)

    Returns
    -------
    ndarray, shape (N, 3)
    """
    vectors_gse = np.asarray(vectors_gse, dtype=float)
    return np.column_stack((-vectors_gse[:, 0],
                            -vectors_gse[:, 1],
                            vectors_gse[:, 2]))


def gse_to_rtn(vectors_gse, times=None, r_hgi=None, method='exact'):
    """
    Convert GSE vector components to RTN.

    Parameters
    ----------
    vectors_gse : ndarray, shape (N, 3)
    times : sequence of datetime, required for method='exact'
    r_hgi : ndarray, shape (N, 3), required for method='exact'
        Spacecraft position in HGI, km.
    method : {'exact', 'approx'}, default='exact'

    Returns
    -------
    ndarray, shape (N, 3)
    """
    if method == 'approx':
        return gse_to_rtn_approx(vectors_gse)

    if method != 'exact':
        raise ValueError(f"Unknown method {method!r}; use 'exact' or 'approx'")
    if times is None or r_hgi is None:
        raise ValueError("method='exact' requires both `times` and `r_hgi`")

    matrices = gse_to_hgi_rotation(times)
    vectors_hgi = np.einsum('nij,nj->ni', matrices,
                            np.asarray(vectors_gse, dtype=float))
    return hgi_to_rtn(vectors_hgi, r_hgi)


# ============================================================================
# SOLAR WIND VELOCITY  (provision for a future plasma source)
# ============================================================================
#
# MAG is a field-only instrument.  Everything in PRODUCT_REQUIREMENTS marked
# needs_velocity=True stays unavailable until one of these sources returns
# something other than None.
#
# To add Aditya's own plasma payload later, write a loader with the same
# signature and register it in VELOCITY_SOURCES.  Nothing else changes.
# ============================================================================

def _velocity_none(t_target, **kwargs):
    """No velocity available — field-only products only."""
    return None


def _velocity_constant(t_target, speed_kms=400.0, **kwargs):
    """
    Uniform anti-sunward flow at a user-supplied bulk speed.

    A stopgap, not a measurement.  Radial-only, so it cannot capture flow
    deflection or the expansion signature that the expansion-corrected
    remapping fits for.  Use 'Simple' remapping with this.

    Parameters
    ----------
    t_target : sequence of datetime
    speed_kms : float, default=400.0
        Bulk solar wind speed in km/s.
    """
    n = len(t_target)
    v_rtn = np.zeros((n, 3))
    v_rtn[:, 0] = float(speed_kms)
    return list(t_target), v_rtn


def _velocity_csv(t_target, path=None, time_col='time',
                  columns=('v_r', 'v_t', 'v_n'), **kwargs):
    """
    Read velocity from a CSV with an ISO-8601 time column and RTN components.

    Lets you pair MAG with WIND/DSCOVR/ACE plasma data, or with an ASPEX
    export, without changing any pipeline code.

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

    import pandas as pd

    frame = pd.read_csv(path)
    missing = [c for c in (time_col,) + tuple(columns) if c not in frame.columns]
    if missing:
        raise ValueError(f"{path}: missing column(s) {missing}. "
                         f"Found: {list(frame.columns)}")

    times = [pd.Timestamp(t).to_pydatetime().replace(tzinfo=None)
             for t in frame[time_col]]
    v_rtn = frame[list(columns)].to_numpy(dtype=float)

    finite = np.isfinite(v_rtn).all(axis=1)
    times = [t for t, ok in zip(times, finite) if ok]
    return times, v_rtn[finite]


#: Registry of velocity providers.  Add ASPEX/SWIS here when it is available.
VELOCITY_SOURCES = {
    'none': _velocity_none,
    'constant': _velocity_constant,
    'csv': _velocity_csv,
    # 'aspex-swis': _velocity_aspex_swis,   # TODO: Aditya-L1 plasma payload
}


def load_velocity(source, t_target, **kwargs):
    """
    Fetch solar wind velocity in RTN from a registered source.

    Parameters
    ----------
    source : str
        A key of `VELOCITY_SOURCES`.
    t_target : sequence of datetime
        Times the caller wants covered.
    **kwargs
        Passed through to the chosen provider.

    Returns
    -------
    tuple (times, v_rtn) or None
        None means "no velocity available" — the caller should disable the
        velocity-dependent products rather than fail.
    """
    if source not in VELOCITY_SOURCES:
        raise ValueError(f"Unknown velocity source {source!r}. "
                         f"Available: {sorted(VELOCITY_SOURCES)}")
    return VELOCITY_SOURCES[source](t_target, **kwargs)


def available_products(has_velocity):
    """
    Which ATHARV products are producible given the data on hand.

    Parameters
    ----------
    has_velocity : bool

    Returns
    -------
    dict
        Product name -> bool.
    """
    return {name: (has_velocity or not spec['needs_velocity'])
            for name, spec in PRODUCT_REQUIREMENTS.items()}


# ============================================================================
# TOP-LEVEL LOADER
# ============================================================================

def load_aditya_l1(paths, t_start=None, t_end=None, frame_method='exact',
                   velocity_source='none', velocity_kwargs=None,
                   apply_quality_flag=True, verbose=True):
    """
    Load Aditya-L1 MAG L2 data as ATHARV-pipeline-ready arrays.

    The returned dictionary uses the same names and conventions as the
    variables inside `ATHARV.ipynb`, so the existing plotting and remapping
    code consumes it unchanged.

    Parameters
    ----------
    paths : str or sequence of str
        L2 netCDF file(s), glob, or directory.
    t_start, t_end : datetime, optional
        Clip to this interval. Defaults to the full file coverage.
    frame_method : {'exact', 'approx'}, default='exact'
        GSE -> RTN conversion route.
    velocity_source : str, default='none'
        Key into `VELOCITY_SOURCES`.
    velocity_kwargs : dict, optional
        Extra arguments for the velocity provider.
    apply_quality_flag : bool, default=True
    verbose : bool, default=True

    Returns
    -------
    dict
        't_B'        : list of datetime
        'B_rtn'      : ndarray (N, 3), nT
        'B_gse'      : ndarray (N, 3), nT — as measured
        'R_sc_hgi'   : ndarray (N, 3), km
        't_R_sc'     : list of datetime (same as 't_B')
        't_V'        : list of datetime, or None
        'V_rtn'      : ndarray (M, 3) or None
        'has_velocity' : bool
        'products'   : dict from `available_products`
        'meta'       : loading metadata
    """
    data = load_mag_l2(paths, apply_quality_flag=apply_quality_flag,
                       verbose=verbose)

    times = data['t']
    B_gse = data['B_gse']
    r_gse = data['r_gse']

    # Clip before the (relatively costly) coordinate work.
    # Accept ISO strings as well as datetimes, so callers (notebook cells,
    # the CLI, other scripts) can pass whichever is natural.
    t_start = parse_iso(t_start)
    t_end = parse_iso(t_end)

    if t_start is not None or t_end is not None:
        lo = t_start if t_start is not None else times[0]
        hi = t_end if t_end is not None else times[-1]
        if lo > hi:
            raise ValueError(f"t_start ({lo}) is after t_end ({hi}).")
        keep = np.array([lo <= t <= hi for t in times], dtype=bool)
        if not keep.any():
            raise ValueError(
                f"No samples between {lo} and {hi}. "
                f"File coverage is {times[0]} → {times[-1]}."
            )
        times = [t for t, ok in zip(times, keep) if ok]
        B_gse = B_gse[keep]
        r_gse = r_gse[keep] if r_gse is not None else None
        if verbose:
            print(f"✂️  Clipped to {len(times)} samples "
                  f"({times[0]} → {times[-1]})")

    if r_gse is None:
        raise ValueError("L2 file has no spacecraft position variables; "
                         "cannot build the RTN/HGI frames.")

    if verbose:
        print(f"🧭 Transforming GSE → RTN ({frame_method})...")

    # Position and field share one frame evaluation
    origin, matrices = gse_to_hgi_frame(times)
    R_sc_hgi = origin + np.einsum('nij,nj->ni', matrices, r_gse)

    if frame_method == 'approx':
        B_rtn = gse_to_rtn_approx(B_gse)
    else:
        B_hgi = np.einsum('nij,nj->ni', matrices, B_gse)
        B_rtn = hgi_to_rtn(B_hgi, R_sc_hgi)

    if verbose:
        au = np.linalg.norm(R_sc_hgi, axis=1).mean() / 149597870.7
        print(f"   Heliocentric distance: {au:.4f} AU")

    # ---- Velocity (absent for a MAG-only run) ----
    velocity = load_velocity(velocity_source, times, **(velocity_kwargs or {}))
    has_velocity = velocity is not None

    if verbose:
        if has_velocity:
            print(f"🌬️  Velocity source: {velocity_source} "
                  f"({len(velocity[0])} samples)")
        else:
            print("🌬️  No velocity source — field-only products available.")

    products = available_products(has_velocity)

    return {
        't_B': times,
        'B_rtn': B_rtn,
        'B_gse': B_gse,
        'B_gsm': data['B_gsm'],
        'B_err_gse': data['B_err_gse'],
        'R_sc_hgi': R_sc_hgi,
        't_R_sc': list(times),
        't_V': velocity[0] if has_velocity else None,
        'V_rtn': velocity[1] if has_velocity else None,
        'has_velocity': has_velocity,
        'products': products,
        'meta': {
            'files': data['files'],
            'frame_method': frame_method,
            'velocity_source': velocity_source,
            'n_samples': len(times),
            # The interval actually loaded, which is what the products show —
            # not the requested bounds, which may run past the data.
            'coverage': (times[0], times[-1]),
            'span_token': span_token(times[0], times[-1]),
            'span_label': span_label(times[0], times[-1]),
        },
    }


# ============================================================================
# PLOTTING
# ============================================================================
#
# These reproduce the four ATHARV products for Aditya-L1 input.  They live
# here rather than inline in the notebook so that they can be exercised from
# a plain script — the upstream notebook keeps its whole pipeline inside one
# button callback, which makes anything inside it untestable and hard to
# deploy.  The notebook stays thin: widgets and wiring only.
#
# Styling deliberately mirrors `ATHARV.ipynb` so Aditya output is directly
# comparable with the Wind/PSP/SolO figures.
# ============================================================================

def decimate(n_samples, max_points=600):
    """
    Index stride keeping a 3D quiver plot legible and fast to animate.

    MAG L2 is 10-second cadence — 8640 samples a day, versus the ~1200 the
    upstream tool sees at 1-minute cadence.  Drawing one arrow per sample is
    unreadable and makes a 180-frame rotation take many minutes.

    Parameters
    ----------
    n_samples : int
    max_points : int, default=600

    Returns
    -------
    ndarray of int
        Indices to plot.
    """
    if n_samples <= max_points:
        return np.arange(n_samples)
    return np.arange(0, n_samples, int(np.ceil(n_samples / max_points)))


def _stamp_span(fig, t_first, t_last, subtitle=None):
    """
    Write the interval a figure covers into its top-left corner.

    A product that says only which day it came from cannot be told apart from
    another run over part of the same day, so the stamp carries the time as
    well as the date, at both ends.  The corner is used because it is the one
    place all four products leave empty — titles, legends and colourbars all
    sit elsewhere.

    Parameters
    ----------
    fig : matplotlib Figure
    t_first, t_last : datetime
        Ends of the plotted series.
    subtitle : str or None, default=None
        None derives the text from the times; pass a string to override it,
        or '' to suppress the stamp.
    """
    text = span_label(t_first, t_last) if subtitle is None else subtitle
    if text:
        fig.text(0.01, 0.99, text, ha='left', va='top',
                 fontsize=9, color='0.35')


def _boundary_indices(times, t_start, t_mo, t_end):
    """Nearest-sample indices for the CME boundary times (None-safe)."""
    def nearest(target):
        if target is None:
            return None
        target = _as_utc_naive([target])[0]
        return int(np.argmin([abs((t - target).total_seconds()) for t in times]))
    return nearest(t_start), nearest(t_mo), nearest(t_end)


def plot_temporal(t_B, B_rtn, title='Aditya-L1 MAG — Temporal ATHARV',
                  t_start=None, t_mo=None, t_end=None, max_points=600,
                  subtitle=None):
    """
    Temporal ATHARV: the B vector drawn along a time axis in 3D.

    Needs magnetic field only.

    Parameters
    ----------
    t_B : list of datetime
    B_rtn : ndarray, shape (N, 3)
        Field in RTN, nT.
    title : str
    t_start, t_mo, t_end : datetime, optional
        Draw CME / magnetic-obstacle boundary planes.
    max_points : int, default=600
        Arrow budget; see `decimate`.

    Returns
    -------
    fig, ax
    """
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize, TwoSlopeNorm, to_rgba

    import solgaleo

    idx = decimate(len(t_B), max_points)
    times = [t_B[i] for i in idx]
    B = np.asarray(B_rtn)[idx]

    X = mdates.date2num(times)
    Y = np.zeros_like(X)
    Z = np.zeros_like(X)
    Bx, By, Bz = B[:, 0], B[:, 1], B[:, 2]
    B_mag = np.linalg.norm(B, axis=1)

    norm_mag = Normalize(vmin=np.nanmin(B_mag), vmax=np.nanmax(B_mag))
    normed = np.clip(norm_mag(B_mag), 0, 1)

    fig = plt.figure(figsize=(12, 7))
    ax = fig.add_subplot(111, projection='3d')
    ax.view_init(elev=20, azim=-80)

    xlen, ylen, zlen = 4, 1, 1
    x_duration = X[-1] - X[0]
    xrange = 1.1 * x_duration
    yrange = xrange * ylen / xlen
    zrange = xrange * zlen / xlen
    centre = (X.max() + X.min()) / 2
    xlim = (centre - xrange / 2, centre + xrange / 2)
    scale = 0.707 / np.max(B_mag)

    cmap = plt.get_cmap('viridis')

    for i in range(len(X)):
        if np.isnan(normed[i]):
            continue
        ax.quiver(X[i], Y[i], Z[i],
                  -Bx[i] * scale * x_duration / xlen,
                  -By[i] * scale * yrange / ylen,
                  Bz[i] * scale * zrange / zlen,
                  color=to_rgba(cmap(normed[i]), alpha=1),
                  arrow_length_ratio=0.1, linewidth=1.2)

    br_lim = max(abs(np.nanmin(Bx)), abs(np.nanmax(Bx)))
    scatter = ax.scatter(X, Y - yrange / 2 * 0.9, Z - zrange / 2 * 0.9,
                         c=Bx, cmap='seismic',
                         norm=TwoSlopeNorm(vmin=-br_lim, vcenter=0, vmax=br_lim),
                         s=0.5)

    ax.set_box_aspect([xlen, ylen, zlen])
    ax.text2D(0.5, 0.95, title, transform=ax.transAxes, ha='center', fontsize=14)
    ax.set_xlabel('$-R$', labelpad=100)
    ax.set_ylabel('$T$')
    ax.set_zlabel('$N$')
    ax.set_yticklabels([])
    ax.set_zticklabels([])
    ax.set_xlim(*xlim)
    ax.set_ylim(-yrange / 2, yrange / 2)
    ax.set_zlim(-zrange / 2, zrange / 2)

    locator = mdates.AutoDateLocator(maxticks=10)
    locator.intervald[1] = [1, 2, 5, 10, 15, 30]
    ax.xaxis.set_major_locator(locator)
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d\n%H:%M'))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', UserWarning)
        fig.autofmt_xdate()
    for label in ax.get_xticklabels():
        label.set_fontsize(8)

    sm = ScalarMappable(cmap=cmap, norm=norm_mag)
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=fig.add_axes([0.85, 0.4, 0.008, 0.3]))
    cbar.set_label('$|B|$ (nT)', fontsize=12)

    cbar_br = fig.colorbar(scatter, cax=fig.add_axes([0.15, 0.4, 0.008, 0.3]))
    cbar_br.ax.yaxis.set_ticks_position('left')
    cbar_br.ax.yaxis.set_label_position('left')
    cbar_br.set_label(r'$B_{R}$ (nT)', fontsize=12)

    i_start, i_mo, i_end = _boundary_indices(times, t_start, t_mo, t_end)
    for index, colour, label in ((i_start, 'blue', 'CME Start'),
                                 (i_mo, 'blueviolet', 'MO Start'),
                                 (i_end, 'red', 'CME End')):
        if index is None:
            continue
        solgaleo.draw_time_plane(ax, X[index], color=colour, alpha=0.2)
        ax.plot([X[index]] * 2, [0, 0], [ax.get_zlim()[0], 0],
                color='k', linestyle='--', linewidth=1)
        ax.scatter([], [], [], color=colour, label=label, marker='s', alpha=0.2)
    if i_start is not None or i_mo is not None or i_end is not None:
        ax.legend(loc='upper center', ncol=3, bbox_to_anchor=(0.5, 0.93))

    fig.subplots_adjust(left=0.05, right=0.95, top=0.95, bottom=0.0)
    _stamp_span(fig, t_B[0], t_B[-1], subtitle)
    return fig, ax


def plot_hodogram(t_B, B_rtn, title='Aditya-L1 MAG — $B_N$ vs $B_T$',
                  t_start=None, t_mo=None, t_end=None, subtitle=None):
    """
    Hodogram: B_N against B_T on a polar grid, coloured by time.

    Flux-rope rotation shows up as a smooth arc.  Needs magnetic field only.

    Returns
    -------
    fig, ax
    """
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from mpl_toolkits.axes_grid1 import make_axes_locatable

    B = np.asarray(B_rtn)
    B_T, B_N = B[:, 1], B[:, 2]
    t_num = mdates.date2num(t_B)

    i_start, i_mo, i_end = _boundary_indices(t_B, t_start, t_mo, t_end)
    lo = 0 if i_start is None else i_start
    hi = len(t_B) - 1 if i_end is None else i_end
    in_window = np.zeros(len(t_B), dtype=bool)
    in_window[lo:hi + 1] = True

    fig, ax = plt.subplots(figsize=(12, 8))
    cax = make_axes_locatable(ax).append_axes('right', size='5%', pad=0.1)

    lim = max(abs(B_T).max(), abs(B_N).max()) * 1.1
    r_max = lim * 2
    for theta in np.linspace(0, 2 * np.pi, 12, endpoint=False):
        ax.plot([0, r_max * np.cos(theta)], [0, r_max * np.sin(theta)],
                color='lightgrey', linewidth=0.5, zorder=0)
    circle = np.linspace(0, 2 * np.pi, 300)
    for radius in np.linspace(r_max / 4, r_max, 6):
        ax.plot(radius * np.cos(circle), radius * np.sin(circle),
                color='lightgrey', linewidth=0.5, zorder=0)

    ax.plot(B_T[~in_window], B_N[~in_window],
            color='lightgrey', alpha=0.7, linewidth=0.8, zorder=1)

    points = np.array([B_T, B_N]).T.reshape(-1, 1, 2)
    segments = np.concatenate([points[:-1], points[1:]], axis=1)
    selected = in_window[:-1] & in_window[1:]

    norm = plt.Normalize(vmin=t_num[lo], vmax=t_num[hi])
    lines = LineCollection(segments[selected], cmap=plt.cm.plasma_r, norm=norm)
    lines.set_array(t_num[:-1][selected])
    lines.set_linewidth(0.8)
    ax.add_collection(lines)

    ax.scatter(B_T[in_window], B_N[in_window], c=t_num[in_window],
               cmap=plt.cm.plasma_r, norm=norm, s=3, zorder=3)

    if i_start is not None:
        ax.scatter(B_T[i_start], B_N[i_start], s=42, marker='^',
                   color='white', edgecolor='black', zorder=4, label='ICME Start')
    if i_mo is not None:
        ax.scatter(B_T[i_mo], B_N[i_mo], s=80, marker='*',
                   color='gold', edgecolor='black', zorder=4, label='ME Start')
    if i_start is not None or i_mo is not None:
        ax.legend(loc='upper right')

    cbar = fig.colorbar(lines, cax=cax)
    cbar.set_label('Time (UTC)', labelpad=15)
    cbar.ax.yaxis.set_major_formatter(mdates.DateFormatter('%m-%d %H:%M'))

    ax.set_xlabel(r'$B_T$ (nT)')
    ax.set_ylabel(r'$B_N$ (nT)')
    ax.set_title(title)
    ax.grid(False)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect('equal', adjustable='box')
    _stamp_span(fig, t_B[0], t_B[-1], subtitle)
    return fig, ax


def plot_angle(t_B, B_rtn, title='Aditya-L1 MAG — field angle vs time',
               t_start=None, t_mo=None, t_end=None, subtitle=None):
    """
    Unwrapped angle of B in the T-N plane against time, coloured by |B|.

    Needs magnetic field only.

    Returns
    -------
    fig, ax
    """
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    B = np.asarray(B_rtn)
    angles = np.degrees(np.unwrap(np.arctan2(B[:, 2], B[:, 1])))
    magnitudes = np.linalg.norm(B, axis=1)

    fig, ax = plt.subplots(figsize=(12, 8))
    scatter = ax.scatter(t_B, angles, c=magnitudes, cmap='viridis', s=5)

    for boundary in (t_start, t_mo, t_end):
        if boundary is not None:
            ax.axvline(_as_utc_naive([boundary])[0], color='k',
                       linestyle='-', linewidth=0.5)

    fig.colorbar(scatter, ax=ax, label='|B| (nT)', pad=0.02)
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%m-%d %H:%M'))
    fig.autofmt_xdate()
    ax.set_ylabel('Angle with $T$ axis (degrees, unwrapped)')
    ax.set_xlabel('Time (UTC)')
    ax.set_title(title)

    ymin, ymax = ax.get_ylim()
    ax.set_yticks(np.arange(np.floor(ymin / 30) * 30,
                            np.ceil(ymax / 30) * 30 + 1, 30))
    ax.grid(True, which='both', linestyle='-', linewidth=0.5, alpha=0.7)
    _stamp_span(fig, t_B[0], t_B[-1], subtitle)
    return fig, ax


# ---------------------------------------------------------------------------
# Spatial product — requires velocity
# ---------------------------------------------------------------------------

def remap_spatial(dataset, t_start=None, t_mo=None, t_end=None,
                  use_expansion_corrected=True, verbose=True):
    """
    Map the time series onto parcel positions at a reference time.

    This is the velocity-dependent half of ATHARV: it answers "where was this
    parcel of plasma when the cloud was frozen at t_c".  It reuses
    `solgaleo`'s remapping unchanged.

    Parameters
    ----------
    dataset : dict
        Output of `load_aditya_l1`. Must have `has_velocity` True.
    t_start, t_mo, t_end : datetime, optional
        CME start, magnetic-obstacle start, CME end.  `t_mo` is required for
        expansion-corrected remapping.
    use_expansion_corrected : bool, default=True
        Falls back to simple ballistic remapping on singularity.
    verbose : bool, default=True

    Returns
    -------
    dict
        'R_remapped' (N, 3) km, 'B_rotated' (N, 3) nT, 't' list of datetime,
        'method' str, 'indices' dict.

    Raises
    ------
    VelocityRequired
        If the dataset carries no velocity.
    """
    import solgaleo

    if not dataset.get('has_velocity'):
        raise VelocityRequired(
            "Spatial ATHARV needs the solar wind bulk velocity, which the "
            "Aditya-L1 magnetometer does not measure.\n"
            "Supply one via `velocity_source=`:\n"
            "  'constant' — uniform radial flow, e.g. velocity_kwargs={'speed_kms': 400}\n"
            "  'csv'      — WIND/DSCOVR/ACE or ASPEX export in RTN\n"
            "Field-only products (temporal, hodogram, angle) need nothing extra."
        )

    times = dataset['t_B']
    B_rtn = dataset['B_rtn']
    R_sc_hgi = dataset['R_sc_hgi']

    V_rtn_interp = solgaleo.interpolate_vector_series(
        dataset['t_V'], dataset['V_rtn'], times, align=False
    )

    # Into HGI, then into the trajectory-aligned frame at the reference time
    V_hgi = solgaleo.batch_rtn_to_hgi(V_rtn_interp, R_sc_hgi)
    B_hgi = solgaleo.batch_rtn_to_hgi(B_rtn, R_sc_hgi)

    i_start, i_mo, i_end = _boundary_indices(times, t_start, t_mo, t_end)
    i_start = 0 if i_start is None else i_start
    i_end = len(times) - 1 if i_end is None else i_end
    i_ref = ((i_mo + i_end) // 2) if i_mo is not None else ((i_start + i_end) // 2)
    t_c = times[i_ref]

    reference = R_sc_hgi[i_ref]
    R_sc_rot = solgaleo.custom_rotate_frame(R_sc_hgi, reference)
    B_rot = solgaleo.custom_rotate_frame(B_hgi, reference)
    V_rot = solgaleo.custom_rotate_frame(V_hgi, reference)

    method = 'simple'
    R_remapped = B_rescaled = None

    if use_expansion_corrected and i_mo is not None:
        try:
            V_c, v_exp, alpha = solgaleo.fit_expansion_parameters(
                times, V_rot, R_sc_rot, i_mo, i_end, i_ref
            )
            dt_mo = np.array([(t - t_c).total_seconds()
                              for t in times[i_mo:i_end + 1]])
            f_mo = 1 + alpha * dt_mo

            if not np.isfinite(alpha):
                raise ValueError('alpha fit is singular (near-symmetric crossing)')
            if np.any(np.abs(f_mo) < 1e-3) or np.any(np.sign(f_mo) != np.sign(f_mo[0])):
                raise ValueError('f(t) crosses zero within the MO interval')

            R_mo = solgaleo.reconstruct_mo_positions(
                times[i_mo:i_end + 1], R_sc_rot[i_mo:i_end + 1],
                t_c, R_sc_rot[i_ref, 0], V_c, alpha
            )
            V_sheath_mean = np.mean(V_rot[i_start:i_mo + 1], axis=0)
            R_sheath = solgaleo.reconstruct_ballistic_positions(
                times[i_start:i_mo], V_sheath_mean, times[i_mo], R_mo[0]
            )
            R_remapped = np.vstack([R_sheath, R_mo])

            if not np.all(np.isfinite(R_remapped)):
                raise ValueError('non-finite values in remapped positions')

            B_rescaled = np.vstack([
                B_rot[i_start:i_mo],
                solgaleo.correct_B_ageing(B_rot[i_mo:i_end + 1], times[i_mo:i_end + 1],
                                          t_c, alpha),
            ])
            method = 'expansion-corrected'

        except Exception as exc:
            if verbose:
                print(f"  ⚠️  Expansion-corrected remapping failed: {exc}")
                print("  ↩️  Falling back to simple remapping...")
            R_remapped = None

    if R_remapped is None:
        V_mean = np.mean(V_rot[i_start:i_end + 1], axis=0)
        R_remapped = solgaleo.reconstruct_ballistic_positions(
            times[i_start:i_end + 1], V_mean, t_c, R_sc_rot[i_ref]
        )
        B_rescaled = B_rot[i_start:i_end + 1]

    if verbose:
        print(f"🗺️  Remapping method: {method}")

    return {
        'R_remapped': R_remapped,
        'B_rotated': B_rescaled,
        't': times[i_start:i_end + 1],
        'method': method,
        'indices': {'start': i_start, 'mo': i_mo, 'end': i_end, 'reference': i_ref},
    }


class VelocityRequired(RuntimeError):
    """Raised when a product needs solar wind velocity that is not available."""


def plot_spatial(remapped, title='Aditya-L1 MAG — Spatial ATHARV',
                 max_points=600, subtitle=None):
    """
    Spatial ATHARV: the B vector at each parcel's reconstructed position.

    Requires the output of `remap_spatial`, and therefore velocity.

    Returns
    -------
    fig, ax
    """
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize, TwoSlopeNorm, to_rgba
    from matplotlib.ticker import MaxNLocator

    AU = 149597870.7

    R = np.asarray(remapped['R_remapped']) / AU
    B = np.asarray(remapped['B_rotated'])

    keep = R[:, 0] >= 0
    if not keep.any():
        raise ValueError('No data points with X >= 0; cannot create plot.')

    idx = decimate(int(keep.sum()), max_points)
    R = R[keep][idx]
    B = B[keep][idx]
    times = [t for t, ok in zip(remapped['t'], keep) if ok]
    times = [times[i] for i in idx]

    X, Y, Z = R[:, 0], R[:, 1], R[:, 2]
    Bx, By, Bz = B[:, 0], B[:, 1], B[:, 2]
    B_mag = np.linalg.norm(B, axis=1)

    norm_mag = Normalize(vmin=np.nanmin(B_mag), vmax=np.nanmax(B_mag))
    normed = np.clip(norm_mag(B_mag), 0, 1)

    fig = plt.figure(figsize=(12, 7))
    ax = fig.add_subplot(111, projection='3d')
    ax.view_init(elev=20, azim=-80)

    xlen, ylen, zlen = 4, 1, 1
    xrange = 1.1 * (X.max() - X.min())
    yrange = xrange * ylen / xlen
    zrange = xrange * zlen / xlen
    centre = (np.abs(X).max() + np.abs(X).min()) / 2
    xlim = (centre - xrange / 2, centre + xrange / 2)
    scale = 0.707 * yrange / np.max(B_mag)

    cmap = plt.get_cmap('viridis')
    for i in range(len(X)):
        if np.isnan(normed[i]):
            continue
        ax.quiver(X[i], Y[i], Z[i],
                  Bx[i] * scale, By[i] * scale, Bz[i] * scale,
                  color=to_rgba(cmap(normed[i]), alpha=1),
                  arrow_length_ratio=0.1, linewidth=1.2)

    br_lim = max(abs(np.nanmin(Bx)), abs(np.nanmax(Bx)))
    scatter = ax.scatter(X, Y, Z - zrange / 2 * 0.9, c=Bx, cmap='seismic',
                         norm=TwoSlopeNorm(vmin=-br_lim, vcenter=0, vmax=br_lim),
                         s=0.5)

    ax.set_box_aspect([xlen, ylen, zlen])
    ax.text2D(0.5, 0.95, title, transform=ax.transAxes, ha='center', fontsize=14)
    ax.set_xlabel('$R_0$ (AU)', labelpad=25)
    ax.set_ylabel('$T_0$ (AU)', labelpad=8)
    ax.set_zlabel('$N_0$ (AU)')
    ax.set_xlim(*xlim)
    ax.set_ylim(-yrange / 2, yrange / 2)
    ax.set_zlim(-zrange / 2, zrange / 2)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=3))
    ax.zaxis.set_major_locator(MaxNLocator(nbins=3))

    # Time labels above the R0 axis
    seconds = np.array([(t - times[0]).total_seconds() for t in times])
    order = np.argsort(X)
    x_unique, first = np.unique(X[order], return_index=True)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=8))
    ticks = ax.get_xticks()
    ticks = ticks[(ticks >= xlim[0]) & (ticks <= xlim[1])]
    for x_pos, offset in zip(ticks, np.interp(ticks, x_unique, seconds[order][first])):
        ax.text(x_pos, 0, zrange / 2 * 1.6,
                (times[0] + _dt.timedelta(seconds=float(offset))).strftime('%m-%d\n%H:%M'),
                ha='center', va='bottom', fontsize=8, color='gray')

    sm = ScalarMappable(cmap=cmap, norm=norm_mag)
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=fig.add_axes([0.85, 0.4, 0.008, 0.3]))
    cbar.set_label('$|B|$ (nT)', fontsize=12)

    cbar_br = fig.colorbar(scatter, cax=fig.add_axes([0.15, 0.4, 0.008, 0.3]))
    cbar_br.ax.yaxis.set_ticks_position('left')
    cbar_br.ax.yaxis.set_label_position('left')
    cbar_br.set_label(r'$B_{R_0}$ (nT)', fontsize=12)

    fig.subplots_adjust(left=0.05, right=0.95, top=0.95, bottom=0.0)
    _stamp_span(fig, remapped['t'][0], remapped['t'][-1], subtitle)
    return fig, ax


# ---------------------------------------------------------------------------
# Animation export
# ---------------------------------------------------------------------------

def rotation_animation(fig, ax, elev=20, azim_start=-60, step=4):
    """
    A full 360-degree azimuthal sweep of a 3D axes — the ATHARV animation.

    Parameters
    ----------
    fig : matplotlib Figure
    ax : matplotlib Axes3D
    elev : float, default=20
    azim_start : float, default=-60
    step : int, default=4
        Degrees per frame. 4 gives 90 frames; the upstream tool uses 2.

    Returns
    -------
    matplotlib.animation.FuncAnimation
    """
    from matplotlib.animation import FuncAnimation

    def update(angle):
        ax.view_init(elev=elev, azim=azim_start + angle)
        return fig,

    return FuncAnimation(fig, update, frames=range(0, 360, step),
                         interval=50, blit=False)


def save_animation(ani, basename, fmt='gif', fps=20, dpi=100):
    """
    Write a rotation animation to GIF and/or MP4.

    GIF goes through `solgaleo.save_gif`, which re-quantises with an adaptive
    palette — smaller files and no external binary.  MP4 needs an ffmpeg build
    that can encode H.264; see `resolve_ffmpeg`.

    Parameters
    ----------
    ani : FuncAnimation
    basename : str
        Output path without extension.
    fmt : {'gif', 'mp4', 'both'}, default='gif'
    fps : int, default=20
    dpi : int, default=100

    Returns
    -------
    list of str
        Paths written.
    """
    import solgaleo

    written = []

    if fmt in ('gif', 'both'):
        path = f'{basename}.gif'
        solgaleo.save_gif(ani, path, fps=fps, dpi=dpi)
        temp = path.replace('.gif', '_raw.gif')
        if os.path.exists(temp):
            os.remove(temp)
        written.append(path)

    if fmt in ('mp4', 'both'):
        import matplotlib as mpl
        from matplotlib.animation import FFMpegWriter

        executable, codec = resolve_ffmpeg()
        mpl.rcParams['animation.ffmpeg_path'] = executable
        if codec != 'libx264':
            print(f"  ⚠️  ffmpeg has no libx264; falling back to {codec}. "
                  "Install imageio-ffmpeg for an H.264-capable build.")

        path = f'{basename}.mp4'
        ani.save(path, writer=FFMpegWriter(fps=fps, bitrate=5000, codec=codec,
                                           extra_args=['-pix_fmt', 'yuv420p']),
                 dpi=dpi * 2)
        print(f'✅ Saved: {path}')
        written.append(path)

    return written


# ---------------------------------------------------------------------------
# Parallel animation export
# ---------------------------------------------------------------------------
#
# Rendering the rotation is where a run spends nearly all of its time: 90
# frames, each a full re-projection of a few hundred 3D arrows, drawn one
# after another by a single core.  The frames are completely independent —
# frame 37 does not care what frame 36 looked like — so they parallelise
# perfectly.  Everything else in the pipeline (reading, the coordinate
# transform, the encode) is seconds at most.
#
# Each worker keeps its own copy of the finished figure and only changes the
# camera angle, so the expensive plot construction happens once per worker,
# not once per frame.  On fork platforms it happens exactly once in total:
# the children inherit the parent's already-drawn figure.
# ---------------------------------------------------------------------------

#: Per-process render state.  Deliberately module-level: it is how the figure
#: reaches a worker without being pickled (it cannot be) on every task.
_FRAME_STATE = {}


def _frame_state_init(rebuild):
    """Pool initialiser for start methods that do not inherit memory."""
    import matplotlib
    matplotlib.use('Agg')
    fig, ax = rebuild()
    _FRAME_STATE['fig'] = fig
    _FRAME_STATE['ax'] = ax


def _render_one_frame(job):
    """Point this process's figure at one azimuth and write the frame."""
    path, elev, azim, dpi, palettise = job
    _FRAME_STATE['ax'].view_init(elev=elev, azim=azim)

    if not palettise:
        _FRAME_STATE['fig'].savefig(path, dpi=dpi)
        return path

    # GIF-bound frames are quantised here rather than in the parent: at
    # ~130 ms a frame it is otherwise the largest remaining serial cost.
    # A palettised PNG round-trips losslessly, so the encoder downstream
    # gets exactly the frame this worker produced.
    import io

    from PIL import Image

    buffer = io.BytesIO()
    _FRAME_STATE['fig'].savefig(buffer, format='png', dpi=dpi)
    buffer.seek(0)
    with Image.open(buffer) as image:
        image.convert('RGB').convert(
            'P', palette=Image.ADAPTIVE, dither=Image.FLOYDSTEINBERG).save(path)
    return path


def render_rotation_frames(fig, ax, frame_dir, azimuths, elev=20, dpi=100,
                           workers=None, rebuild=None, palettise=False):
    """
    Write one PNG per view angle, using `workers` processes.

    Parameters
    ----------
    fig : matplotlib Figure
    ax : matplotlib Axes3D
    frame_dir : str
        Existing directory to write `frame_NNNNN.png` into.
    azimuths : sequence of float
        Camera azimuth for each frame, in order.
    elev : float, default=20
    dpi : int, default=100
        Must match what the encoder expects; it sets the pixel size.
    workers : int, optional
        See `resolve_workers`; None takes the default.  1 renders in this
        process.
    rebuild : callable, optional
        Zero-argument callable returning a fresh `(fig, ax)`.  Required only
        on platforms without `fork`, where a worker cannot inherit the
        parent's figure and has to draw its own.
    palettise : bool, default=False
        Write 256-colour frames, ready for `frames_to_gif`.  Never use this
        for video — H.264 wants the full-colour frames.

    Returns
    -------
    list of str
        Frame paths, in order.
    """
    workers = resolve_workers(workers)
    jobs = [(os.path.join(frame_dir, f'frame_{i:05d}.png'),
             elev, azim, dpi, palettise)
            for i, azim in enumerate(azimuths)]

    if workers <= 1:
        _FRAME_STATE['fig'], _FRAME_STATE['ax'] = fig, ax
        return [_render_one_frame(job) for job in jobs]

    import multiprocessing as mp

    if 'fork' in mp.get_all_start_methods():
        # Copy-on-write hands each child the finished figure for free.
        context = mp.get_context('fork')
        _FRAME_STATE['fig'], _FRAME_STATE['ax'] = fig, ax
        pool_kwargs = {}
    elif rebuild is not None:
        context = mp.get_context('spawn')
        pool_kwargs = {'initializer': _frame_state_init, 'initargs': (rebuild,)}
    else:
        # No way to get the figure into a worker — better slow than wrong.
        _FRAME_STATE['fig'], _FRAME_STATE['ax'] = fig, ax
        return [_render_one_frame(job) for job in jobs]

    # Chunk small enough to stay balanced, large enough to amortise dispatch.
    chunksize = max(1, len(jobs) // (workers * 4))
    with context.Pool(min(workers, len(jobs)), **pool_kwargs) as pool:
        return pool.map(_render_one_frame, jobs, chunksize=chunksize)


def frames_to_gif(paths, filename, fps=20):
    """
    Quantise a rendered frame sequence into one optimised looping GIF.

    Same adaptive-palette, Floyd-Steinberg treatment as `solgaleo.save_gif`,
    reading PNGs instead of an intermediate GIF.  Frames that arrive already
    palettised (`render_rotation_frames(palettise=True)`) are taken as they
    are — quantising twice would only lose colour.

    Parameters
    ----------
    paths : sequence of str
    filename : str
    fps : int, default=20

    Returns
    -------
    str
        `filename`.
    """
    from PIL import Image

    frames = []
    for path in paths:
        with Image.open(path) as image:
            frames.append(image.copy() if image.mode == 'P' else
                          image.convert('RGB').convert(
                              'P', palette=Image.ADAPTIVE,
                              dither=Image.FLOYDSTEINBERG))

    frames[0].save(filename, save_all=True, append_images=frames[1:], loop=0,
                   optimize=True, disposal=2, duration=round(1000 / fps))
    print(f'✅ Saved optimized GIF: {filename}')
    return filename


def frames_to_mp4(paths, filename, fps=20, bitrate_kbps=5000):
    """
    Encode a rendered frame sequence to H.264, matching matplotlib's writer.

    Parameters
    ----------
    paths : sequence of str
        Contiguously numbered `frame_NNNNN.png` files in one directory.
    filename : str
    fps : int, default=20
    bitrate_kbps : int, default=5000

    Returns
    -------
    str
        `filename`.
    """
    import subprocess

    executable, codec = resolve_ffmpeg()
    if codec != 'libx264':
        print(f"  ⚠️  ffmpeg has no libx264; falling back to {codec}. "
              "Install imageio-ffmpeg for an H.264-capable build.")

    subprocess.run(
        [executable, '-y', '-loglevel', 'error',
         '-framerate', str(fps),
         '-i', os.path.join(os.path.dirname(paths[0]), 'frame_%05d.png'),
         '-c:v', codec, '-b:v', f'{bitrate_kbps}k',
         # yuv420p rejects odd dimensions; pad rather than fail on a stray dpi.
         '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2',
         '-pix_fmt', 'yuv420p', filename],
        check=True)
    print(f'✅ Saved: {filename}')
    return filename


def save_rotation(fig, ax, basename, fmt='gif', fps=20, dpi=100, step=4,
                  elev=20, azim_start=-60, workers=None, rebuild=None):
    """
    Render and write the rotation animation, on one core or many.

    With `workers=1` this is `rotation_animation` + `save_animation`, byte for
    byte the original path.  With more — including the default — the frames
    are rendered in parallel and then encoded: the same figure, the same
    angles, the same codec settings, so the products are equivalent either
    way (verified pixel-for-pixel).

    Parameters
    ----------
    fig : matplotlib Figure
    ax : matplotlib Axes3D
    basename : str
        Output path without extension.
    fmt : {'gif', 'mp4', 'both'}, default='gif'
    fps : int, default=20
    dpi : int, default=100
        GIF resolution.  MP4 is rendered at twice this, as it always was.
    step : int, default=4
        Degrees per frame.
    elev, azim_start : float
    workers : int, optional
        See `resolve_workers`; None takes the default.  1 forces the
        original serial path.
    rebuild : callable, optional
        See `render_rotation_frames`.

    Returns
    -------
    list of str
        Paths written.
    """
    workers = resolve_workers(workers)

    if workers <= 1:
        animation = rotation_animation(fig, ax, elev=elev,
                                       azim_start=azim_start, step=step)
        return save_animation(animation, basename, fmt=fmt, fps=fps, dpi=dpi)

    import shutil
    import tempfile

    azimuths = [azim_start + angle for angle in range(0, 360, step)]
    written = []

    # GIF and MP4 are rendered at different resolutions, so they need separate
    # frame sets — which is exactly what the serial path does too.
    for target, target_dpi in (('gif', dpi), ('mp4', dpi * 2)):
        if fmt not in (target, 'both'):
            continue
        frame_dir = tempfile.mkdtemp(prefix='atharv-frames-')
        try:
            paths = render_rotation_frames(fig, ax, frame_dir, azimuths,
                                           elev=elev, dpi=target_dpi,
                                           workers=workers, rebuild=rebuild,
                                           palettise=(target == 'gif'))
            if target == 'gif':
                written.append(frames_to_gif(paths, f'{basename}.gif', fps=fps))
            else:
                written.append(frames_to_mp4(paths, f'{basename}.mp4', fps=fps))
        finally:
            shutil.rmtree(frame_dir, ignore_errors=True)

    return written


def resolve_ffmpeg():
    """
    Locate an ffmpeg binary and pick the best codec it actually supports.

    Distribution ffmpeg builds are often compiled without libx264 — including
    the one on this machine — which makes matplotlib's default MP4 writer fail
    with an opaque `CalledProcessError`.  `imageio-ffmpeg` ships a complete
    static build, so it is preferred when installed.

    Returns
    -------
    executable : str
        Path to the ffmpeg binary.
    codec : str
        'libx264' where available, otherwise 'mpeg4'.
    """
    import shutil
    import subprocess

    candidates = []
    try:
        import imageio_ffmpeg
        candidates.append(imageio_ffmpeg.get_ffmpeg_exe())
    except Exception:
        pass

    found = shutil.which('ffmpeg')
    if found:
        candidates.append(found)

    if not candidates:
        raise RuntimeError(
            "No ffmpeg binary found — MP4 export is unavailable.\n"
            "    pip install imageio-ffmpeg\n"
            "GIF export needs no external binary and always works."
        )

    for executable in candidates:
        try:
            encoders = subprocess.run([executable, '-hide_banner', '-encoders'],
                                      capture_output=True, text=True,
                                      timeout=30).stdout
        except Exception:
            continue
        if 'libx264' in encoders:
            return executable, 'libx264'

    return candidates[0], 'mpeg4'
