#!/usr/bin/env python
"""Compare xgf3d --seis output against forward-modelled seismograms.

This is the physical acceptance test of the Green function extraction: the
reconstructed trace for a source file, against the trace SPECFEM3D itself
computes for that source on the same mesh.

Inputs, and nothing else:

  * the forward NET.STA.CHA.semd files in <forward>/OUTPUT_FILES/,
  * the NET.STA.CHA.semd files xgf3d wrote, and what it printed (--log),
  * mesh_info.h5 and stations/NET.STA.h5 of the database,
  * the writer's own anti-alias filter, replicated line by line from
    src/specfem3D/green_function_stf.F90 (gf_butterworth_sos, gf_sosfiltfilt)
    and checked against the filtered STF the writer stored.

What is compared, and why on the coarse grid
--------------------------------------------
The reconstruction equals the forward trace lowpassed by the database's
Butterworth (the filter was applied to the reciprocal run's source time
function, so it band-limits the whole stored field). The forward trace is
therefore filtered with that same filter, at its native sampling, with the
same zero initial conditions and no taper; its right-edge transient is
excluded from the window rather than hidden.

The comparison is made on the database's own sample times. The filtered
forward trace is oversampled relative to its content (nothing survives above
f_cutoff), so a cubic spline evaluated at those times adds no error that
matters; the extracted trace is never interpolated. Both traces are
band-limited below the coarse Nyquist, so by Parseval the relative L2 on the
coarse grid is the continuous one, up to the window edges.

Nothing is detrended and no mean is removed: the static offset of a
Heaviside response is physics and part of the answer.

The two codes name channels by their own sampling, so the same component can
be BXN in the forward run and MXN in the extraction: traces are matched by
station and component, not by file name. A run with SUPPRESS_UTM_PROJECTION
calls the components Y, X, Z; here they are always N, E, Z.

Output
------
Per station and component: relative L2 misfit ||g - f|| / ||f||, the best-fit
amplitude ratio <g,f>/<f,f> and the misfit after applying it, the peak ratio,
the cross-correlation lag (parabolic sub-sample refinement; positive means
the extracted trace is *later* than the forward one), the largest residual
over the forward peak, and the amplitude-spectrum ratio |G|/|F| over the band
where the forward trace has energy. A rigid time shift and an amplitude error
look identical in relative L2; the lag and the amplitude ratio tell them
apart, and a band-dependent ratio is the signature of a source-time-function
width mismatch.

The threshold applies to every single component whose forward norm is above
--min-component (1 %) of the largest component at that station: near a
radiation node a component is small and its relative error means little. The
others are reported.

Figures: one per station (per component: the overlay, the residual on its
own axis, and the spectrum ratio). gf_summary.py turns several JSONs into one
overview figure and table.

Usage
-----
  gf_compare.py --gf <directory xgf3d wrote to> --log <what it printed>
                --fwd <forward OUTPUT_FILES> --db <GFDB>
                [--json out.json] [--png <dir>] [--threshold X]
                [--min-component 0.01] [--trim-seconds S]

Exit status 1 if --threshold is given and a gated component exceeds it.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import h5py
from scipy.interpolate import CubicSpline

COMPONENTS = ("N", "E", "Z")
# a component's letter with a UTM projection, and without one
COMPONENT_LETTERS = {"N": "NY", "E": "EX", "Z": "Z"}
FILTER_ORDER = 4


# ---------------------------------------------------------------------------
# The writer's filter, replicated from src/specfem3D/green_function_stf.F90
# ---------------------------------------------------------------------------

def gf_butterworth_sos(order, fc, fs):
    """gf_butterworth_sos, verbatim.

    Second-order sections of a Butterworth lowpass via the bilinear transform
    with pre-warped cutoff. Each row is [b0, b1, b2, 1, a1, a2].
    """
    nsections = order // 2
    wc = 2.0 * fs * np.tan(np.pi * fc / fs)
    wc2 = wc * wc
    sos = np.zeros((nsections, 6))
    for k in range(1, nsections + 1):
        pole_real = np.cos(np.pi * (2 * k + order - 1) / (2 * order)) * wc
        b0 = wc2
        b1 = 2.0 * wc2
        b2 = wc2
        a0 = 4.0 * fs * fs - 4.0 * fs * pole_real + wc2
        a1 = 2.0 * wc2 - 8.0 * fs * fs
        a2 = 4.0 * fs * fs + 4.0 * fs * pole_real + wc2
        sos[k - 1] = [b0 / a0, b1 / a0, b2 / a0, 1.0, a1 / a0, a2 / a0]
    return sos


def gf_sos_filter_forward(x, b0, b1, b2, a1, a2):
    """gf_sos_filter_forward: direct form II
    transposed, zero initial conditions."""
    y = np.empty_like(x)
    w1 = 0.0
    w2 = 0.0
    for i in range(len(x)):
        yi = b0 * x[i] + w1
        w1 = b1 * x[i] - a1 * yi + w2
        w2 = b2 * x[i] - a2 * yi
        y[i] = yi
    return y


def gf_sosfiltfilt(x, sos):
    """gf_sosfiltfilt: per section, forward
    pass, then the reversed array through the same forward pass. No padding,
    no taper, zero initial conditions on every pass."""
    y = np.array(x, dtype=np.float64)
    for sec in sos:
        b0, b1, b2, _, a1, a2 = sec
        y = gf_sos_filter_forward(y, b0, b1, b2, a1, a2)
        y = gf_sos_filter_forward(y[::-1], b0, b1, b2, a1, a2)[::-1]
    return y


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def read_log(path):
    """What xgf3d --seis printed: "key = value" lines in titled blocks."""
    keys = {}
    block = ""
    for line in open(path):
        if line.strip() and not line.startswith(" "):
            block = line.strip()
        if " = " in line:
            key, _, val = line.partition("=")
            keys[(block, key.strip())] = val.strip()

    def num(block, key):
        return float(keys[(block, key)])

    stf, axis, loc = "source time function conversion", "output time axis", "source location"
    return {
        "source_x": num(loc, "x"), "source_y": num(loc, "y"), "source_z": num(loc, "z"),
        "source_xi": num(loc, "xi"), "source_eta": num(loc, "eta"), "source_gamma": num(loc, "gamma"),
        "kind": keys[(stf, "kind")],
        "hdur_src": num(stf, "hdur (source file)"), "hdur_target": num(stf, "hdur_target"),
        "hdur_db": num(stf, "hdur_db"), "hdur_corr": num(stf, "hdur_corr"),
        "khalf": int(keys[(stf, "kernel half length")]), "guard": keys[(stf, "guard")] == "T",
        "note": keys[(stf, "note")],
        "dt": num(axis, "dt"), "subsample_step": int(keys[(axis, "subsample_step")]),
        "nt_db": int(keys[(axis, "nt_db")]), "npad": int(keys[(axis, "npad")]), "nt": int(keys[(axis, "nt")]),
        "t0_db": num(axis, "t0_db"), "t0": num(axis, "t0"), "t_first": num(axis, "t(1)"),
        "element": keys[(loc, "morton_hex")],
    }


def read_semd(directory, station, t_first, dt):
    """The three components of a station as {N,E,Z: trace} and their times.

    The files hold single precision. The times are rebuilt from the first one
    and the sampling in double precision, and only checked against the file.
    t_first None takes the file's own."""
    traces = {}
    names = {}
    t = None
    for c, letters in COMPONENT_LETTERS.items():
        files = [p for x in letters for p in Path(directory).glob(f"{station}.??{x}.semd")]
        if len(files) != 1:
            raise SystemExit(f"{directory}: expected one {c} component of {station}, found {len(files)}")
        data = np.loadtxt(files[0])
        if not np.all(np.isfinite(data)):
            # NaN compares false with any threshold, so it would pass the gate
            raise SystemExit(f"{files[0]}: holds values that are not finite")
        first = data[0, 0] if t_first is None else t_first
        tc = first + np.arange(len(data)) * dt
        if np.max(np.abs(tc - data[:, 0])) > 1e-5 * max(1.0, abs(tc[-1])):
            raise SystemExit(f"{files[0]}: its times are not {first} + i * {dt}")
        if t is not None and len(tc) != len(t):
            raise SystemExit(f"{station}: the three components have different lengths")
        t = tc
        traces[c] = data[:, 1]
        names[c] = files[0].name.split(".")[2]
    return t, traces, names


def _scalar(v):
    """The writer stores scalar attributes as arrays of shape (1,)."""
    return np.asarray(v).reshape(-1)[0]


def read_db(db, station):
    """The database's own statement of dt, t0, subsample_step and the
    station's hdur, f_cutoff and stored (filtered) STF."""
    db = Path(db)
    with h5py.File(db / "mesh_info.h5", "r") as f:
        a = f.attrs
        mesh = {"dt": float(_scalar(a["dt"])), "t0": float(_scalar(a["t0"])),
                "nstep": int(_scalar(a["nstep"])), "subsample_step": int(_scalar(a["subsample_step"]))}
    with h5py.File(db / "stations" / f"{station}.h5", "r") as f:
        a = f.attrs
        sta = {"hdur": float(_scalar(a["hdur"])), "f_cutoff": float(_scalar(a["f_cutoff"])),
               "x": float(_scalar(a["x"])), "y": float(_scalar(a["y"])),
               "stf": np.array(f["stf"][:], dtype=np.float64)}
    return mesh, sta


# ---------------------------------------------------------------------------
# The checks
# ---------------------------------------------------------------------------

def preflight_filter(mesh, sta):
    """Rebuild the writer's stored STF from the analytic Gaussian and the
    replicated filter, and compare with what the writer stored (float32).

    This shares no code with the writer, so a wrong pre-warp or pole angle
    in the replication fails here, before any waveform is compared.
    """
    nstep, dt, t0, hdur = mesh["nstep"], mesh["dt"], mesh["t0"], sta["hdur"]
    t = (np.arange(1, nstep + 1) - 1) * dt - t0
    raw = np.exp(-(t / hdur) ** 2) / (np.sqrt(np.pi) * hdur)
    sos = gf_butterworth_sos(FILTER_ORDER, sta["f_cutoff"], 1.0 / dt)
    rebuilt = gf_sosfiltfilt(raw, sos)
    stored = sta["stf"]
    if stored.shape != rebuilt.shape:
        raise SystemExit(f"stored stf has {stored.shape[0]} samples, nstep is {nstep}")
    err = np.max(np.abs(rebuilt - stored)) / np.max(np.abs(stored))
    return err


def lag_by_xcorr(g, f, dt_sub):
    """Cross-correlation lag of g relative to f, in samples, refined with a
    parabola through the peak. Positive: g is later than f.

    The first differences are correlated, not the traces: a Heaviside
    response carries a static offset, and even after removing the mean a
    finite record keeps a pedestal whose self-correlation is a triangle
    peaking at zero lag, which pulls the peak inward (0.06 samples on the
    self-check below). Differencing removes DC exactly and leaves the
    impulse responses, whose correlation peak is where the delay is.
    """
    dg = np.diff(g)
    df = np.diff(f)
    n = len(dg)
    c = np.correlate(dg, df, mode="full")           # peaks at index (n - 1) + d for g delayed by d
    k = int(np.argmax(c))
    if 0 < k < len(c) - 1:
        cm, c0, cp = c[k - 1], c[k], c[k + 1]
        denom = cm - 2.0 * c0 + cp
        delta = 0.5 * (cm - cp) / denom if denom != 0.0 else 0.0
    else:
        delta = 0.0
    lag_samples = (k - (n - 1)) + delta
    return lag_samples, lag_samples * dt_sub


def lag_convention_selfcheck():
    """The sign convention above, asserted on a synthetic delay."""
    t = np.arange(400) * 0.5
    f = np.exp(-((t - 60.0) / 8.0) ** 2)
    g = np.exp(-((t - 61.5) / 8.0) ** 2)     # g is 3 samples (1.5 s) later
    lag_s, lag_sec = lag_by_xcorr(g, f, 0.5)
    if abs(lag_s - 3.0) > 0.05:
        raise SystemExit(f"lag convention self-check failed: {lag_s} samples for a +3 shift")


def spectrum_ratio(g, f, dt, f_cutoff, floor=1e-2):
    """|G|/|F| over the comparison window.

    Both traces get the same Hann taper, so the ratio is fair; the mean is
    kept, so the ratio at the lowest frequencies is the ratio of the static
    offsets. The ratio is only reported where the forward spectrum is above
    `floor` of its maximum -- below that it is noise over noise -- and below
    f_cutoff, beyond which the database holds nothing by construction.
    Returns the frequencies, the ratio (NaN outside the kept band), and the
    RMS of ln(ratio) over the band, a single band-mismatch number.
    """
    n = len(g)
    w = np.hanning(n)
    G = np.abs(np.fft.rfft(g * w))
    F = np.abs(np.fft.rfft(f * w))
    freqs = np.fft.rfftfreq(n, d=dt)
    keep = (freqs > 0.0) & (freqs <= f_cutoff) & (F >= floor * F.max())
    ratio = np.full_like(F, np.nan)
    ratio[keep] = G[keep] / F[keep]
    if keep.sum() >= 2:
        rms_log = float(np.sqrt(np.mean(np.log(ratio[keep]) ** 2)))
        band = (float(freqs[keep].min()), float(freqs[keep].max()))
    else:
        rms_log, band = float("nan"), (float("nan"), float("nan"))
    return freqs, ratio, rms_log, band


def compare_component(g, f):
    norm_f = np.sqrt(np.sum(f * f))
    if norm_f == 0.0:
        return None
    resid = g - f
    rel_l2 = np.sqrt(np.sum(resid * resid)) / norm_f
    amp = float(np.dot(g, f) / np.dot(f, f))
    resid_s = g - amp * f
    rel_l2_scaled = np.sqrt(np.sum(resid_s * resid_s)) / norm_f
    peak_f = np.max(np.abs(f))
    return {
        "rel_l2": float(rel_l2),
        "amp_ratio": amp,
        "rel_l2_after_scale": float(rel_l2_scaled),
        "peak_ratio": float(np.max(np.abs(g)) / peak_f),
        "max_resid_over_peak": float(np.max(np.abs(resid)) / peak_f),
    }


def compare_station(station, plan, t_gf, gf, t_f, fwd, sos, trim_seconds, f_cutoff):
    dt_sub = plan["dt"] * plan["subsample_step"]
    khalf = plan["khalf"]

    # the forward trace, band-limited exactly as the database is
    fwd_filt = {c: gf_sosfiltfilt(fwd[c], sos) for c in COMPONENTS}

    # the window on the coarse grid: inside the forward record, clear of
    # the GF's trailing zero-extended samples and of the filter's right-edge
    # transient on the forward trace
    t_end = t_f[-1] - max(khalf * dt_sub, trim_seconds)
    idx = np.where((t_gf >= t_f[0]) & (t_gf <= t_end))[0]
    if khalf > 0:
        idx = idx[idx < plan["nt"] - khalf]
    if len(idx) < 10:
        raise SystemExit(f"{station}: fewer than 10 overlapping samples")

    result = {
        "plan": plan,
        "window": {"t_start": float(t_gf[idx[0]]), "t_end": float(t_gf[idx[-1]]),
                   "n": int(len(idx)), "dt_sub": dt_sub},
    }
    aligned = {}
    for c in COMPONENTS:
        spl = CubicSpline(t_f, fwd_filt[c])
        f_on_gf = spl(t_gf[idx])
        g = gf[c][idx]
        m = compare_component(g, f_on_gf)
        if m is None:
            result[c] = {"rel_l2": None}
            continue
        lag_s, lag_sec = lag_by_xcorr(g, f_on_gf, dt_sub)
        m["lag_samples"] = float(lag_s)
        m["lag_seconds"] = float(lag_sec)
        freqs, ratio, rms_log, band = spectrum_ratio(g, f_on_gf, dt_sub, f_cutoff)
        m["spectrum_ratio_rms_log"] = rms_log
        m["spectrum_band_hz"] = list(band)
        result[c] = m
        aligned[c] = {"t": t_gf[idx], "g": g, "f": f_on_gf, "freqs": freqs, "ratio": ratio}

    # The station as a vector: the error over the three components relative to
    # the signal over the three. For diagnosis: an error that is large in one
    # component and small here sits near a radiation node.
    comps = [c for c in COMPONENTS if c in aligned]
    den = sum(float(np.sum(aligned[c]["f"] ** 2)) for c in comps)
    if comps and den > 0.0:
        num = sum(float(np.sum((aligned[c]["g"] - aligned[c]["f"]) ** 2)) for c in comps)
        gf = sum(float(np.dot(aligned[c]["g"], aligned[c]["f"])) for c in comps)
        peak = max(float(np.max(np.abs(aligned[c]["f"]))) for c in comps)
        rmax = max(float(np.max(np.abs(aligned[c]["g"] - aligned[c]["f"]))) for c in comps)
        result["vector"] = {"rel_l2": float(np.sqrt(num / den)), "amp_ratio": gf / den,
                            "max_resid_over_peak": rmax / peak if peak > 0.0 else None}
    else:
        result["vector"] = {"rel_l2": None, "amp_ratio": None, "max_resid_over_peak": None}
    return result, aligned


def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def plot_station(station, result, aligned, png_dir, source_label, f_cutoff):
    """Per component: the overlay, the residual on its own axis, and the
    amplitude-spectrum ratio. The residual gets its own scale on purpose --
    at 1e-3 of the peak it is invisible on the overlay, and scaling it by a
    fixed factor hides how large it is."""
    plt = _mpl()
    p = result["plan"]

    fig = plt.figure(figsize=(14, 10.5))
    # per component: an overlay row, a residual row, a spacer row; the
    # spectrum panel spans the first two on the right
    gs = fig.add_gridspec(nrows=9, ncols=4, height_ratios=[3.0, 1.2, 0.45] * 3,
                          width_ratios=[1, 1, 1, 0.9], hspace=0.12, wspace=0.35)

    for b, c in enumerate(COMPONENTS):
        if c not in aligned:
            continue
        a = aligned[c]
        m = result[c]
        t, g, f = a["t"], a["g"], a["f"]

        ax_o = fig.add_subplot(gs[3 * b, 0:3])
        ax_r = fig.add_subplot(gs[3 * b + 1, 0:3], sharex=ax_o)
        ax_s = fig.add_subplot(gs[3 * b:3 * b + 2, 3])

        ax_o.plot(t, f, "k-", lw=1.0, label="forward, writer-filtered")
        ax_o.plot(t, g, "r--", lw=1.0, label="extracted")
        ax_o.set_ylabel(f"{c} [m]")
        ax_o.set_title(f"{c}   rel L2 {m['rel_l2']:.3e}   amplitude {m['amp_ratio']:.5f}   "
                       f"lag {m['lag_seconds']:+.3f} s   max resid/peak {m['max_resid_over_peak']:.2e}",
                       fontsize=9, loc="left")
        ax_o.grid(True, alpha=0.3)
        ax_o.legend(loc="upper right", fontsize=7)
        ax_o.tick_params(labelbottom=False)

        # the residual in units of its own decade, so the scale sits in the
        # label rather than as an offset text colliding with the axis
        resid = g - f
        rmax = np.max(np.abs(resid))
        if rmax > 0:
            ex = int(np.floor(np.log10(rmax)))
            ax_r.plot(t, resid / 10.0 ** ex, "b-", lw=0.7)
            ax_r.set_ylim(-1.15 * rmax / 10.0 ** ex, 1.15 * rmax / 10.0 ** ex)
            ax_r.set_ylabel(f"diff. [1e{ex:d} m]", fontsize=8)
        else:
            ax_r.plot(t, resid, "b-", lw=0.7)
            ax_r.set_ylabel("diff. [m]", fontsize=8)
        ax_r.axhline(0.0, color="0.5", lw=0.5)
        ax_r.grid(True, alpha=0.3)
        if b == 2:
            ax_r.set_xlabel("time after origin [s]")
        else:
            ax_r.tick_params(labelbottom=False)

        ok = np.isfinite(a["ratio"])
        if ok.any():
            ax_s.semilogx(a["freqs"][ok], a["ratio"][ok], "m-", lw=1.0)
            lo = min(0.95, float(np.nanmin(a["ratio"][ok])) * 0.99)
            hi = max(1.05, float(np.nanmax(a["ratio"][ok])) * 1.01)
            ax_s.set_ylim(max(lo, 0.0), min(hi, 3.0))
            ax_s.set_xlim(a["freqs"][ok].min() * 0.8, f_cutoff)
        ax_s.axhline(1.0, color="0.5", lw=0.6)
        ax_s.axvline(f_cutoff, color="0.6", lw=0.6, ls=":")
        ax_s.grid(True, which="both", alpha=0.3)
        ax_s.set_title(f"|G|/|F|   rms ln {m['spectrum_ratio_rms_log']:.2e}", fontsize=8)
        ax_s.set_ylabel("extracted / forward", fontsize=8)
        if b == 2:
            ax_s.set_xlabel("frequency [Hz]", fontsize=8)
        ax_s.tick_params(labelsize=7)

    v = result.get("vector", {})
    vtxt = f"   station vector rel L2 {v['rel_l2']:.3e}, amplitude {v['amp_ratio']:.5f}" \
        if v.get("rel_l2") is not None else ""
    fig.suptitle(f"{station}   {p['distance_km']:.1f} km from the source   {source_label} "
                 f"({p['kind']}, hdur_corr {p['hdur_corr']:.3f} s, K = {p['khalf']}, "
                 f"guard {p['guard']})   element {p['element']}{vtxt}", fontsize=10)
    out = Path(png_dir) / f"{station}.gf_compare.png"
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gf", required=True, help="directory with xgf3d's NET.STA.CHA.semd files")
    ap.add_argument("--log", required=True, help="what xgf3d --seis printed")
    ap.add_argument("--fwd", required=True, help="OUTPUT_FILES of the forward run")
    ap.add_argument("--db", required=True, help="the GFDB directory")
    ap.add_argument("--json", help="write all numbers here")
    ap.add_argument("--png", help="directory for one figure per station")
    ap.add_argument("--label", default="", help="name of the source, for the figures and the JSON")
    ap.add_argument("--threshold", type=float, help="exit 1 if a gated component's relative L2 exceeds this")
    ap.add_argument("--min-component", type=float, default=0.01,
                    help="gate only components above this fraction of the station's largest (default 0.01)")
    ap.add_argument("--trim-seconds", type=float, default=5.0,
                    help="seconds excluded at the end of the forward record (the filter's edge transient)")
    ap.add_argument("--preflight-tol", type=float, default=1e-6)
    args = ap.parse_args()

    lag_convention_selfcheck()

    plan = read_log(args.log)
    stations = sorted(p.stem for p in (Path(args.db) / "stations").glob("*.h5"))
    if not stations:
        raise SystemExit(f"no stations in {args.db}")

    out = {"label": args.label, "filter": {"order": FILTER_ORDER}, "stations": {}}
    worst = 0.0
    for station in stations:
        mesh, sta = read_db(args.db, station)
        for key, val in (("dt", mesh["dt"]), ("subsample_step", mesh["subsample_step"]),
                         ("t0_db", mesh["t0"]), ("hdur_db", sta["hdur"])):
            if abs(plan[key] - val) > 1e-9 * max(1.0, abs(val)):
                raise SystemExit(f"{station}: xgf3d says {key} = {plan[key]} but the database says {val}")

        err = preflight_filter(mesh, sta)
        if err > args.preflight_tol:
            raise SystemExit(f"{station}: the replicated filter does not reproduce the stored STF ({err:.1e})")
        out["filter"].update({"f_cutoff": sta["f_cutoff"], "preflight_stf_rebuild_rel_err": float(err)})
        sos = gf_butterworth_sos(FILTER_ORDER, sta["f_cutoff"], 1.0 / mesh["dt"])

        t_gf, gf, names_gf = read_semd(args.gf, station, plan["t_first"], mesh["dt"] * mesh["subsample_step"])
        t_f, fwd, names_f = read_semd(args.fwd, station, None, mesh["dt"])
        if len(t_gf) != plan["nt"]:
            raise SystemExit(f"{station}: xgf3d says nt = {plan['nt']}, its files have {len(t_gf)} samples")

        p = dict(plan, distance_km=float(np.hypot(sta["x"] - plan["source_x"], sta["y"] - plan["source_y"])) / 1e3)
        result, aligned = compare_station(station, p, t_gf, gf, t_f, fwd, sos, args.trim_seconds, sta["f_cutoff"])
        result["channels"] = {c: [names_gf[c], names_f[c]] for c in COMPONENTS}

        norm = {c: float(np.sqrt(np.sum(aligned[c]["f"] ** 2))) if c in aligned else 0.0 for c in COMPONENTS}
        biggest = max(norm.values())
        if biggest == 0.0:
            raise SystemExit(f"{station}: the forward traces are identically zero")

        w = result["window"]
        print(f"\n{args.label} {station}  {p['distance_km']:.1f} km  ({p['kind']}, hdur_corr {p['hdur_corr']:.4f} s, "
              f"khalf {p['khalf']}, guard {p['guard']})")
        print(f"  window {w['t_start']:.2f} .. {w['t_end']:.2f} s, {w['n']} samples at {w['dt_sub']:.4g} s")
        print(f"  {'comp':4s} {'rel L2':>11s} {'amp ratio':>11s} {'L2 scaled':>11s} {'peak ratio':>11s} "
              f"{'lag [s]':>9s} {'maxres/pk':>10s} {'spec rms':>9s}  gated")
        for c in COMPONENTS:
            m = result[c]
            if m.get("rel_l2") is None:
                # a component that should be silent must be silent here too
                raise SystemExit(f"{station}: the forward {c} trace is identically zero")
            m["gated"] = norm[c] > args.min_component * biggest
            print(f"  {c:4s} {m['rel_l2']:11.4e} {m['amp_ratio']:11.6f} {m['rel_l2_after_scale']:11.4e} "
                  f"{m['peak_ratio']:11.6f} {m['lag_seconds']:+9.4f} "
                  f"{m['max_resid_over_peak']:10.3e} {m['spectrum_ratio_rms_log']:9.2e}  {m['gated']}")
            if m["gated"]:
                if not np.isfinite(m["rel_l2"]):
                    raise SystemExit(f"{station} {c}: the misfit is not finite")
                worst = max(worst, m["rel_l2"])
        out["stations"][station] = result

        if args.png:
            Path(args.png).mkdir(parents=True, exist_ok=True)
            plot_station(station, result, aligned, args.png, args.label, sta["f_cutoff"])

    out["worst_rel_l2"] = float(worst)
    print(f"\nworst gated component, relative L2: {worst:.4e}")
    if args.json:
        Path(args.json).parent.mkdir(parents=True, exist_ok=True)
        with open(args.json, "w") as f:
            json.dump(out, f, indent=2)

    if args.threshold is not None and worst > args.threshold:
        print(f"FAIL: {worst:.4e} exceeds the threshold {args.threshold:.4e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
