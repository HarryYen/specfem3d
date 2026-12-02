#!/usr/bin/env python3
"""
Structural check of a SPECFEM3D Cartesian Green function database
(flavor 'cartesian', format version 1).

Checks every file, dataset and attribute name, type and shape of the on-disk
format, the element ids and the completion flags. It does not check the
physics (see the extraction tools for that).

Usage:
    python gf_check_database.py /path/to/gf_database [--require-complete]

Exit code 0 if the database conforms, 1 otherwise.
"""

import argparse
import re
import sys
from pathlib import Path

try:
    import h5py
    import numpy as np
except ImportError:
    print("Error: h5py and numpy are required. Install with: pip install h5py numpy")
    sys.exit(1)

FORMAT_VERSION = 1
# note: string tags (flavor, medium) are compared case-insensitively

# name -> (kind, shape) ; kind 'i' integer, 'f' float64, 'S' string
MESH_INFO_ATTRS = {
    "flavor": ("S", None), "format_version": ("i", (1,)), "scale_displ": ("f", (1,)),
    "dt": ("f", (1,)), "t0": ("f", (1,)), "nstep": ("i", (1,)), "nt_subsampled": ("i", (1,)),
    "subsample_step": ("i", (1,)), "buffer_size": ("i", (1,)), "neighbor_shells": ("i", (1,)),
    "ngllx": ("i", (1,)), "gf_min_period": ("f", (1,)), "utm_projection_zone": ("i", (1,)),
    "suppress_utm_projection": ("i", (1,)), "use_sources_receivers_z": ("i", (1,)),
    "bbox": ("f", (6,)), "attenuation": ("i", (1,)), "anisotropy": ("i", (1,)), "ngnod": ("i", (1,)),
}
STATION_ATTRS = {k: ("f", (1,)) for k in (
    "latitude", "longitude", "depth", "x", "y", "z", "hdur", "f_cutoff",
    "factor_force_source", "time_shift")}
FLAG_ATTRS = {k: ("i", (1,)) for k in ("computed_N", "computed_E", "computed_Z", "computed_ALL")}
DISP_ATTRS = {"dt": ("f", (1,)), "subsample_step": ("i", (1,)), "nsnap": ("i", (1,)),
              "cx": ("f", (1,)), "cy": ("f", (1,)), "cz": ("f", (1,)), "hdur": ("f", (1,)),
              "f_cutoff": ("f", (1,)), "ngll": ("i", (1,))}
COORD_ATTRS = {"cx": ("f", (1,)), "cy": ("f", (1,)), "cz": ("f", (1,)),
               "morton_hex": ("S", None), "medium": ("S", None)}


class Checker:
    def __init__(self):
        self.errors = []

    def fail(self, msg):
        self.errors.append(msg)

    def attrs(self, obj, spec, where):
        for name, (kind, shape) in spec.items():
            if name not in obj.attrs:
                self.fail(f"{where}: missing attribute '{name}'")
                continue
            val = obj.attrs[name]
            if kind == "S":
                if not isinstance(val, (bytes, str, np.bytes_, np.str_)):
                    self.fail(f"{where}: attribute '{name}' is not a string")
                continue
            arr = np.asarray(val)
            if kind == "i" and not np.issubdtype(arr.dtype, np.integer):
                self.fail(f"{where}: attribute '{name}' is {arr.dtype}, expected integer")
            if kind == "f" and arr.dtype != np.float64:
                self.fail(f"{where}: attribute '{name}' is {arr.dtype}, expected float64")
            if shape is not None and arr.shape != shape:
                self.fail(f"{where}: attribute '{name}' has shape {arr.shape}, expected {shape}")

    def dataset(self, f, name, shape, where, real=True):
        if name not in f:
            self.fail(f"{where}: missing dataset '{name}'")
            return None
        d = f[name]
        if d.shape != shape:
            self.fail(f"{where}: dataset '{name}' has shape {d.shape}, expected {shape}")
        if real and d.dtype not in (np.float32, np.float64):
            self.fail(f"{where}: dataset '{name}' is {d.dtype}, expected float32/float64")
        return d


def text(val):
    return val.decode() if isinstance(val, (bytes, np.bytes_)) else str(val)


def scalar(val):
    return np.asarray(val).flat[0]


def check(db, require_complete):
    c = Checker()
    mi_path = db / "mesh_info.h5"
    if not mi_path.is_file():
        c.fail("missing mesh_info.h5")
        return c
    with h5py.File(mi_path, "r") as f:
        c.attrs(f, MESH_INFO_ATTRS, "mesh_info.h5")
        if c.errors:
            return c
        if text(f.attrs["flavor"]).strip().lower() != "cartesian":
            c.fail(f"mesh_info.h5: flavor is '{text(f.attrs['flavor'])}', expected 'cartesian'")
        if scalar(f.attrs["format_version"]) != FORMAT_VERSION:
            c.fail(f"mesh_info.h5: format_version {scalar(f.attrs['format_version'])} != {FORMAT_VERSION}")
        ngll = int(scalar(f.attrs["ngllx"]))
        nstep = int(scalar(f.attrs["nstep"]))
        step = int(scalar(f.attrs["subsample_step"]))
        nt = int(scalar(f.attrs["nt_subsampled"]))
        nbuf = int(scalar(f.attrs["buffer_size"]))
        if step < 1 or nt != nstep // step:
            c.fail(f"mesh_info.h5: nt_subsampled {nt} != nstep {nstep} // subsample_step {step}")

    stations = sorted((db / "stations").glob("*.h5"))
    if not stations:
        c.fail("no station files in stations/")
    for sp in stations:
        with h5py.File(sp, "r") as f:
            c.attrs(f, STATION_ATTRS, f"stations/{sp.name}")
            c.attrs(f, FLAG_ATTRS, f"stations/{sp.name}")
            c.dataset(f, "stf", (nstep,), f"stations/{sp.name}")
            if require_complete and scalar(f.attrs.get("computed_ALL", 0)) != 1:
                c.fail(f"stations/{sp.name}: computed_ALL is not 1")

    elem_dirs = sorted(p for p in (db / "elements").glob("*") if p.is_dir())
    if not elem_dirs:
        c.fail("no element directories in elements/")
    gll = (ngll, ngll, ngll)  # h5py shows the Fortran dimensions reversed
    for ed in elem_dirs:
        where = f"elements/{ed.name}"
        if not re.fullmatch(r"[0-9A-F]{16}", ed.name):
            c.fail(f"{where}: directory name is not 16 upper-case hex digits")
        cp = ed / "coordinates.h5"
        if not cp.is_file():
            c.fail(f"{where}: missing coordinates.h5")
        else:
            with h5py.File(cp, "r") as f:
                c.dataset(f, "xyz", gll + (3,), where + "/coordinates.h5")
                c.dataset(f, "elevation", gll, where + "/coordinates.h5")
                c.attrs(f, COORD_ATTRS, where + "/coordinates.h5")
                if "morton_hex" in f.attrs and text(f.attrs["morton_hex"]).strip() != ed.name:
                    c.fail(f"{where}/coordinates.h5: morton_hex '{text(f.attrs['morton_hex'])}' != directory name")
                if "medium" in f.attrs and text(f.attrs["medium"]).strip().lower() != "elastic":
                    c.fail(f"{where}/coordinates.h5: medium '{text(f.attrs['medium'])}' != 'elastic'")
        for sf in sorted(ed.glob("*.h5")):
            if sf.name == "coordinates.h5":
                continue
            w = f"{where}/{sf.name}"
            if not (db / "stations" / sf.name).is_file():
                c.fail(f"{w}: no matching stations/{sf.name}")
            with h5py.File(sf, "r") as f:
                c.attrs(f, FLAG_ATTRS, w)
                d = c.dataset(f, "displacement", (nt,) + gll + (3, 3), w)
                if d is not None:
                    c.attrs(d, DISP_ATTRS, w + ":displacement")
                    want = (min(nbuf, nt),) + gll + (3, 1)
                    if d.chunks != want:
                        c.fail(f"{w}: displacement chunks {d.chunks}, expected {want}")
                if require_complete and scalar(f.attrs.get("computed_ALL", 0)) != 1:
                    c.fail(f"{w}: computed_ALL is not 1")

    print(f"checked mesh_info.h5, {len(stations)} station file(s), {len(elem_dirs)} element(s)")
    return c


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("db_path", type=Path, help="Green function database directory")
    parser.add_argument("--require-complete", action="store_true",
                        help="also require computed_ALL = 1 on every station and element file")
    args = parser.parse_args()
    if not args.db_path.is_dir():
        print(f"Error: {args.db_path} is not a directory")
        sys.exit(1)
    c = check(args.db_path, args.require_complete)
    for e in c.errors:
        print("FAIL:", e)
    print("OK" if not c.errors else f"{len(c.errors)} problem(s) found")
    sys.exit(0 if not c.errors else 1)


if __name__ == "__main__":
    main()
