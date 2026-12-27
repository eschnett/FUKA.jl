# FUKA.jl

Read initial data computed by [FUKA](https://github.com/FUKA-ID/fuka)
(Frankfurt University/Kadath initial data) from Julia, and evaluate them at
arbitrary points. FUKA.jl calls the same exporters as the Einstein Toolkit
thorn [KadathImporter](https://github.com/FUKA-ID/KadathImporter), through
the C interface `libfuka` in `FUKA_jll`.

* [![GitHub
  CI](https://github.com/eschnett/FUKA.jl/workflows/CI/badge.svg)](https://github.com/eschnett/FUKA.jl/actions)
* [![Codecov](https://codecov.io/gh/eschnett/FUKA.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/eschnett/FUKA.jl)

```julia
using FUKA

x = range(-10, 10; length=101)
sol = read_solution(BNS, "BNS_TOTAL.togashi.30.6.0.0.2.8.q1.r09.info",
                    x, zero(x), zero(x))
sol.alpha   # lapse
sol.rho     # rest-mass density
```

`read_solution(type, info_file, x, y, z)` takes the type of initial data
(`BH`, `BBH`, `NS`, `BNS` or `BHNS`), the `.info` file of a solution (the
`.dat` file must be next to it), and arrays of Cartesian coordinates. It
returns a `NamedTuple` of arrays, one per field (`fields(type)`): lapse,
shift, 3-metric and extrinsic curvature, and for neutron stars also density,
specific internal energy, pressure and 3-velocity. Units are G = c = M☉ = 1.
The origin of the coordinates of a binary is its centre of mass.

FUKA.jl 0.2 uses FUKA 3, which also reads solutions computed by FUKA 2. For
binaries whose centre of mass FUKA stores with a nonzero `y` coordinate (e.g.
after eccentricity reduction), FUKA 3 places the origin differently from FUKA
2, which did not put it at the centre of mass.

FUKA.jl works on Linux and macOS. (FUKA does not support Windows: among
other things, it opens its binary data files in text mode.)

`read_info(info_file)` returns the parameters in the `.info` file as a nested
`NamedTuple`, e.g. the separation and the stars' masses of a binary:

```julia
info = read_info("BNS_TOTAL.togashi.30.6.0.0.2.8.q1.r09.info")
info.binary.distance        # 30.6
info.binary.ns1.madm        # 1.4
info.binary.ns1.eosfile     # "togashi.lorene"
```

Numbers become `Float64`, `on` and `off` become `true` and `false`, other
values stay strings. So do all values in the block `metadata`, which says which
version of FUKA wrote the file.

EOS tables which are given in the `.info` file without a directory are looked
up in `$HOME_KADATH/eos`. If the environment variable `HOME_KADATH` is not set,
then they are looked up in a copy of the EOS tables that come with FUKA.
`FUKA.eos_path(info.binary.ns1.eosfile)` returns where FUKA finds the table.

## FUKA's programs

FUKA.jl also provides FUKA's solvers and readers, e.g. `fuka_bns_solve` and
`fuka_bns_reader`, as apps. With Julia 1.12 or later, install them with

```julia-repl
pkg> app add FUKA
```

This puts them into `~/.julia/bin`, which needs to be on your `PATH`. Then,
e.g.

```sh
fuka_bh_solve                     # writes a default configuration, initial_bh.info
fuka_bh_solve initial_bh.info     # solves it
fuka_bh_reader BH_TOTAL_BC.0.5.0.s0.r09.info
```

From Julia, `FUKA.run_program("fuka_bh_solve", ["initial_bh.info"])` does
the same. `FUKA.PROGRAMS` lists all programs.

FUKA keeps solutions of isolated compact objects, which it uses to set up
binaries, in `$HOME_KADATH/COs`. If `HOME_KADATH` is not set, this is in a
scratch directory, `FUKA.home_kadath()`. The programs use OpenBLAS unless
`LBT_DEFAULT_LIBS` names another BLAS library, and one thread per process
unless `OMP_NUM_THREADS` is set.

FUKA solves for its initial data with a sparse Newton-Krylov method, using
MUMPS. The environment variable `KADATH_LINSOLVE` selects another method:
`mumps` (sparse direct) or `scalapack` (dense direct, as in FUKA 2).

The programs are MPI programs. To run one in parallel, start it with the
`mpiexec` of the MPI implementation that `FUKA_jll` uses, e.g. with MPI.jl's
[`mpiexecjl`](https://juliaparallel.org/MPI.jl/stable/usage/#Julia-wrapper-for-mpiexec)
and an environment that contains MPI.jl:

```sh
mpiexecjl --project=path/to/environment -n 16 fuka_bh_solve initial_bh.info
```
