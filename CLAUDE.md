# FUKA.jl

Julia package that reads initial data computed by FUKA (Frankfurt
University/Kadath) and evaluates them at arbitrary points. All code is in
`src/FUKA.jl`; tests are in `test/runtests.jl`; user documentation is the
README and the docstrings.

## How it works

- `read_solution` calls `fuka_export` in `libfuka`, a C interface that ships
  in `FUKA_jll` (built by Yggdrasil), not in this repository. It calls the
  same exporters as the Einstein Toolkit thorn KadathImporter. Changing that
  interface means a new `FUKA_jll` release and a `[compat]` bump.
- FUKA's solvers and readers (`fuka_<type>_solve`, `fuka_<type>_reader`) are
  executables in `FUKA_jll`. `FUKA.PROGRAMS`, the `[apps]` table in
  `Project.toml`, and the generated `@main` submodules must list the same
  programs; a test checks this.
- FUKA needs `HOME_KADATH` (EOS tables in `eos`, isolated-object solutions in
  `COs`). Every call into FUKA sets it to `FUKA.home_kadath()`: the user's
  `HOME_KADATH`, or a scratch directory filled with the EOS tables from
  `FUKA_jll`. That setup must stay safe when several MPI processes run it at
  once.
- FUKA keeps global state (the EOS), so only one solution can be read at a
  time.
- Units are FUKA's: G = c = M☉ = 1.

## The `.info` file

A Boost property-tree INFO file: `key value` lines and nested
`name { … }` blocks, e.g. `binary { ns1 { madm 1.4 … } }`. Values are
numbers, `on`/`off`, or strings such as `eosfile togashi.lorene`. A bare
`eosfile` name refers to `FUKA.home_kadath()/eos`, not to the directory of
the `.info` file (`FUKA.eos_path`). The `.dat` file with the same stem must
be next to it.

`read_info` parses it in pure Julia, following Boost's own parser
(`boost/property_tree/detail/info_parser_read.hpp`) line by line, with
the same error messages where possible. Every number becomes a `Float64`
(as FUKA stores them), so a field's type does not depend on how a value
happens to be written (`35` versus `30.6`). The block `metadata` is the
exception: its values stay strings, since a git hash can look like a number.

## Platforms and versions

- Linux and macOS only. FUKA does not support Windows (it opens its binary
  files in text mode); CI does not test it.
- Julia 1.10 or later. Apps (`pkg> app add FUKA`) need Julia 1.12, so the
  `@main` entry points are guarded with `@static if isdefined(Base, Symbol("@main"))`.

## Testing

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

The tests download FUKA's example solutions (BH, BBH, NS, BNS, BHNS, and an
old BHNS solution computed by FUKA 2) from GitHub at pinned commits and check
their SHA-256 sums, so they need network access. Use these examples for new
tests instead of adding data files.

CI runs on macOS and Linux, aarch64 and x64, with Julia 1 and 1.10.

Julia 1.12+'s Pkg rewrites `Project.toml` (the `[apps]` table and key
order) when it instantiates or tests. The content is unchanged; don't
commit that reformatting along with other work.

## Conventions

- Keep the README and docstrings in step with the API; docstrings explain
  units, conventions and FUKA's quirks in plain prose.
- Commit subjects are short and imperative, sometimes prefixed with the
  area (`Project: Allow SHA 1.0`, `README: Clarify`).
