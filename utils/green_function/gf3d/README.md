# `gf3d`: Green functions in memory

A ctypes binding to `lib/libgf3d.so`, the Green function extraction library
of `src/gf3d/`. It runs the same code `bin/xgf3d` runs. What it adds is
getting seismograms and their partial derivatives into numpy arrays without
a process launch and a file per trace per iteration, which is what a source
inversion needs.

This is the SPECFEM3D Cartesian package. specfem3d_globe ships a package
and a library of the same names for its own databases; the two must not be
installed in one environment. The package checks at import that the
library it found reads Cartesian databases (`gf3d_flavor()`), and refuses a
globe library with a message saying so.

## Building the library

The package is pure Python, but the library it binds is not:

```bash
./configure --with-hdf5 HDF5_INC=<dir> HDF5_LIBS=-L<dir>
make gf3d
```

That writes `lib/libgf3d.so` (and `lib/libgf3d.a`, `include/gf3d.h`,
`include/gf3d.mod` for C and Fortran callers). The HDF5 library directories
are baked into the shared object as an rpath, so nothing needs
`LD_LIBRARY_PATH`, except the compiler's own runtime if the tree was built
with a module-provided compiler.

With `--enable-openmp`, a handle that holds its element
(`max_elements > 0`) computes the stations over `OMP_NUM_THREADS` threads,
every number the same as on one. Set `OMP_NUM_THREADS` when several
processes share a node; with it unset, each takes every core.

## Using it

```bash
pip install -e utils/green_function          # or set PYTHONPATH
```

The package finds the library through `$GF3D_LIB` if set, else
`<repo>/lib/libgf3d.so` relative to itself, else the system search path. A
build outside the source tree needs `GF3D_LIB`.

```python
import numpy as np
import gf3d

with gf3d.Database("EXAMPLES/applications/green_function_database/flat/GFDB") as db:
    cmt = gf3d.CMTSource.read(".../CMTSOLUTION")
    r = db.partials(cmt)

    r.data          # (nstations, 3, nt), metres, components N, E, Z
    r.t             # (nt,), seconds, t = 0 at the centroid time
    r.dp            # (nstations, 10, 3, nt)
    r.dp_names      # ['Mrr','Mtt','Mpp','Mrt','Mrp','Mtp','lat','lon','dep','tim']
    r.dp_units      # ['m/dyne-cm', ..., 'm/deg', 'm/deg', 'm/km', 'm/s']
    r.station_ids   # ['GF.S01', 'GF.S02', 'GF.S03']
```

The partials are analytic and exactly linear in the moment tensor, so

```python
(r.dp[:, :6] * np.asarray(cmt.tensor)[None, :, None, None]).sum(1)
```

reproduces `r.data` to round-off with the CMTSOLUTION's own numbers, in
dyne·cm (the Harvard convention of the solver's CMTSOLUTION). That identity
is the cheapest check that an inversion is using the partials the way the
library means them.

`db.seismograms(source)` skips the partials. `db.plan(source)` answers what
the output axis will be without extracting anything.
`db.locate(latorUTM, longorUTM, depth)` says which element a point falls
in. A `ForceSource` works wherever a `CMTSource` does, except that it has
no partials.

`Result.to_stream()` returns an obspy `Stream` if obspy is installed
(`pip install -e 'utils/green_function[obspy]'`); nothing else in the
package needs it.

### Positions and units

A source position is the three numbers of a SPECFEM3D source file, in the
conventions of the run that wrote the database (`db.info` says which):

| | with a UTM projection | `SUPPRESS_UTM_PROJECTION = .true.` |
|---|---|---|
| `latorUTM`, `longorUTM` | degrees, projected to the database's zone | mesh y and x, m |

| | default | `USE_SOURCES_RECEIVERS_Z = .true.` |
|---|---|---|
| `depth` | km below the free surface | z, m |

The partials `lat`, `lon` and `dep` are derivatives with respect to those
three numbers, so their units follow the database: `m/deg` or `m/m`, and
`m/km` or `m/m`. `Database.partial_names()` and `Result.dp_units` give the
database's own. Components N, E and Z are the mesh's y, x and z, and
`Result.channels` gives the names `xgf3d` writes (`MXN`, `BXY`, ...: the
band letter follows the stored sampling, the component letters the
projection).

A source file whose position lines are labelled `latitude:` and
`longitude:` is read with `geographic = True`. Such a source is refused,
with `GF_ERR_ARG`, by a database built without a UTM projection, where it
would otherwise be read as metres.

### Doing the contraction yourself

A seismogram is one dot product per sample between an element's stored
displacement and 375 weights that depend only on the source (the
`w_{p,ijk}` of the user manual's Green function chapter). A sampler that
evaluates many sources in one element can take the two ingredients and do
the rest itself, on a GPU for instance:

```python
W = db.weights(cmt, kind=2)              # locates; W.w (375,), W.dw (9, 375), W.scale (nstations,)
u = db.element_block(W.location.ielem)   # float32 (nstations, 3, nt_db, 375), read once per element
x = W.scale[:, None, None] * (u @ W.w)   # (nstations, 3, nt_db), before the source time function

p = db.plan(cmt)
k = gf3d.stf_kernel(p.kind_stf, p.hdur_corr, p.dt_sub, p.trunc)
```

`x` converted with `k` as `stf_kernel`'s docstring writes out is
`db.seismograms(cmt).data` to rounding; `u @ W.dw[c]` likewise gives the
first nine columns of `db.partials(cmt).dp` (the centroid time has no
weight: it shifts the trace). The source time function is the caller's:
`db.plan` gives the library's own kernel parameters, and any others are
allowed.

- `element_block(ielem, stations=..., nt=...)` reads a station subset and
  only the first `nt` samples; the last `plan.khalf` converted samples need
  data past the prefix, so read that many more than you keep. `out=`
  takes a preallocated (e.g. pinned) float32 buffer.
- It reads from disk on every call and never touches the element cache:
  `cache_stats` counts its files in `files_read` and nothing else. Keep the
  blocks yourself, keyed by `W.location.ielem`.
- `weights` reads no displacement once the handle has the element's
  coordinates. A source that moves into another element changes
  `W.location.ielem`; the forward model jumps there, as the mesh's strain
  does.

`EXAMPLES/applications/green_function_database/api_demos/python/gf3d_sampler_demo.py`
does all of this on the example database and checks it against
`seismograms` and `partials`.

## Things worth knowing

**`t = 0` is the centroid time**, not the origin time. The CMTSOLUTION's
`time shift` is carried in `cmt.time_shift` and applied only when an
absolute start time is needed, as `to_stream()` does. Putting it into the
trace instead is a mistake that looks right in isolation and is wrong by
the shift against real data.

**Errors are exceptions, never a crash.** Every failure (a database that
is not there, a source outside it, a NaN, a closed handle) raises
`GF3DError` with `.code`, `.name` and `.message`. `err.code ==
gf3d.GF_ERR_NO_ELEMENT` is the one an inversion should expect: a trial
source that wandered outside the database, which stores only the elements
around its GF locations.

**A sampler should open with `max_elements`.** An extraction reads its
element's displacement for every station from disk, and on a large
database that read is most of the cost. A handle opened as
`gf3d.Database(path, max_elements=N)` keeps the `N` elements it used most
recently in memory and drops the least recently used one to make room; a
position inside a kept element reads no displacement. Every handle also
keeps the coordinates its locates read for the `max(10, N)` elements used
most recently. The numbers are the same to the bit either way. Each element
costs `db.info["bytes_per_element"]`; `db.cache_stats` reports hits,
misses, evictions, the elements held and the files read. The default, `0`,
keeps nothing.

**The library is not thread-safe** and this package serialises calls on a
module-level lock. The process-wide state is the last error message, the
search tree, and specfem's own parameter modules. Extraction is a C call,
so other Python threads keep running; they just wait at the library's door.

**Two databases can be open at once**, each with its own projection, but
the search tree is rebuilt each time an extraction switches between them,
so alternating is slow.

**The onset warning** fires when a trace already carries more than about
1e-3 of its peak at the first sample. It means the source time function
conversion is reaching back past the start of the stored record and the
first arrivals may be contaminated: a longer reciprocal run, or a later
`t0`, is the cure. It is a warning and not an error because whether it
matters depends on the arrival being measured.

## Relation to the rest of the tree

| | |
|---|---|
| `include/gf3d.h` | the C ABI this binds, and the document of record for units, shapes and index order |
| `src/gf3d/gf3d_capi.F90` | the `bind(C)` façade behind it |
| `src/gf3d/gf3d.F90` | the same library for a Fortran caller (`use gf3d`) |
| `bin/xgf3d` | the command-line tool, for ASCII output |
| `tests/gf3d/9f.test_gf_python.sh` | checks this package against `xgf3d`'s own output |
| `EXAMPLES/applications/green_function_database/api_demos/` | runnable demonstrations, Fortran and Python |
