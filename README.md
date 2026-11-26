# FUKA.jl

Read initial data computed by [FUKA](https://bitbucket.org/fukaws/fuka)
(Frankfurt University/Kadath initial data) from Julia, and evaluate them at
arbitrary points. FUKA.jl calls the same exporters as the Einstein Toolkit
thorn [KadathImporter](https://bitbucket.org/fukaws/kadathimporter), through
the C interface `libfuka` in `FUKA_jll`.

* [![GitHub
  CI](https://github.com/eschnett/FUKA.jl/workflows/CI/badge.svg)](https://github.com/eschnett/FUKA.jl/actions)
* [![Codecov](https://codecov.io/gh/eschnett/FUKA.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/eschnett/FUKA.jl)

```julia
using FUKA

x = range(-10, 10; length=101)
sol = read_solution(BNS, "BNS_TOTAL.togashi.30.6.0.0.2.8.q1.0.0.09.info",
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

FUKA.jl works on Linux and macOS. (FUKA does not support Windows: among
other things, it opens its binary data files in text mode.)

EOS tables which are given in the `.info` file without a directory are looked
up in `$HOME_KADATH/eos`. If the environment variable `HOME_KADATH` is not set,
then they are looked up in the EOS tables that come with FUKA.

The `FUKA_jll` package also provides FUKA's solvers and readers as
executables, e.g. `fuka_bns_solve` and `fuka_bns_reader`. These are MPI
programs. Run them with `HOME_KADATH` set to a writable directory, and
with `LBT_DEFAULT_LIBS` pointing to a BLAS library, e.g. that of
`OpenBLAS32_jll`. (This is very Julia-specific, we should probably wrap
these binaries in this package instead.)
