# Green function database example

This example builds a reciprocal Green function database (GFDB) with SPECFEM3D Cartesian:
for each station, three forward simulations with a point force at the station (directions
N, E and Z) write the displacement of a small set of elements around chosen GF locations
to HDF5 files. Seismograms for sources inside those elements can later be computed from
the database without running the solver again. The target `validate` does so for eight sources
and compares the result with forward simulations.

The model is the one of `../meshfem3D_examples/simple_model`: a 1 x 1 degree block, 30 km
deep, UTM zone 11, 64 x 64 elements on 4 MPI slices, with an acoustic layer at about 19-21 km
depth. Two variants differ only in the free surface:

| variant | free surface |
|---|---|
| `flat` | z = 0 |
| `topo` | smooth ramp in x (maximum slope 5 %, +/- 1 km) and a 500 m bump above GF location (d) |

The surface is written by `make_interfaces.py`; all other input is in `common/DATA/`:

- `STATIONS`: three stations at the surface, at least 20 km from the absorbing boundaries
- `GF_LOCATIONS`: (a) mid-block at 10 km, (b) 3 km, (c) 50 m from an MPI slice boundary at
  8 km, (d) under the bump at 5 km depth
- `Par_file`: `simple_model` with `USE_FORCE_POINT_SOURCE = .true.` and the `GF_*` entries

## Running

Compile SPECFEM3D with HDF5 (`./configure --with-hdf5 ...; make`, and `make gf3d` for
`validate`), then from this directory:

```
uv run snakemake --cores 4  --config variant=flat     # stations one after another
uv run snakemake --cores 12 --config variant=topo     # three stations in parallel
uv run snakemake --cores 8  --config variant=topo -- validate   # database and validation
```

`uv` installs the Python packages listed in `uv.lock` into `.venv/`. The example uses
Python 3.12 (`.python-version`), which uv downloads if it is not installed: one of
Snakemake's dependencies (`immutables`) has no prebuilt package for newer Python versions.
On clusters whose compute nodes have no internet access, run `uv sync` once on a login
node before submitting the workflow.

Each simulation uses 4 MPI ranks; `--cores` sets how many stations run at the same time.
Inside a Slurm allocation use `--config MPIRUN="srun -n {nproc} --exact"`. Other settings
(`SPECFEM_DIR`, `SPECFEM_BIN`, `NPROC`, `NSTEP`, `FACTOR_FORCE`) are described at the top
of the `Snakefile`.

The workflow runs:

1. `mesh`: assembles `<variant>/db_base/DATA`, runs `xmeshfem3D` and `xgenerate_databases`
2. `setup_station`: one run directory per station under `<variant>/simulations/`
3. `reciprocal`: `xspecfem3D` for the N, E and Z force, one after another per station
4. `manifest`: `utils/green_function/gf_build_manifest.py`
5. `check`: `utils/green_function/gf_check_database.py --require-complete`

The database is written to `<variant>/GFDB/`.

## Validation

`validate` first builds the database if needed, then:

1. `forward`: one forward simulation for each of eight sources, a moment tensor and a force
   near each GF location, shifted by about 0.3 element. (c) is shifted across the MPI slice
   boundary, into a neighbor element. The sources are defined in the `Snakefile`: six
   different non-zero moment tensor components, three different non-zero force components.
2. `extract`: `bin/xgf3d --seis` for the same sources
3. `compare`: `utils/green_function/gf_compare.py`, misfits and one figure per station
4. `location`: `utils/green_function/gf_check_location.py`, source position against the solver
5. `summary`, `gate`: one table and figure per variant; fails if the relative L2 misfit of a
   component exceeds `THRESHOLD` (5e-3). Components smaller than 1 % of the largest one at
   their station are reported but not judged.
6. `guard`: a source shorter than the database can represent must be reported as `GUARD`

The results are in `validation_output/<variant>/`. Reference tables are in
`validation_output/gf_compare_summary_<variant>.md`.

## Notes

- The three components of one station must run one after another: they write into the same
  element files. Different stations may run at the same time.
- Each station run has its own `DATABASES_MPI/` directory with links to the mesh files,
  because the solver writes a test file into `LOCAL_PATH` at startup.
- The source time function and half duration in the FORCESOLUTION are replaced by the
  database source time function (a Gaussian of half duration `T/10` filtered with a
  Butterworth low-pass, `T` = database period). `hdurorf0` only enters the start time.
