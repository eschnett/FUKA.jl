"""
    FUKA

Read initial data computed by [FUKA](https://github.com/FUKA-ID/fuka)
(Frankfurt University/Kadath initial data) and evaluate it at arbitrary
points. This calls the exporters that the Einstein Toolkit thorn
KadathImporter uses, through the C interface `libfuka` in `FUKA_jll`.

See [`read_solution`](@ref) and [`read_info`](@ref). FUKA's solvers and readers can be installed as
apps, e.g. `fuka_bns_solve`, or run with [`FUKA.run_program`](@ref).
"""
module FUKA

using FUKA_jll: FUKA_jll, libfuka
using OpenBLAS32_jll: OpenBLAS32_jll
using Scratch: @get_scratch!

export IDType, BH, BBH, NS, BNS, BHNS
export FUKAError, fields, read_info, read_solution

"""
    IDType

The type of a FUKA solution: `BH` (black hole), `BBH` (binary black hole),
`NS` (neutron star), `BNS` (binary neutron star) or `BHNS` (black hole and
neutron star). The values match the C interface's.
"""
@enum IDType::Cint BH = 0 BBH = 1 NS = 2 BNS = 3 BHNS = 4

const VACUUM_FIELDS = (:alpha, :betax, :betay, :betaz,
                       :gxx, :gxy, :gxz, :gyy, :gyz, :gzz,
                       :kxx, :kxy, :kxz, :kyy, :kyz, :kzz)
const MATTER_FIELDS = (:rho, :eps, :press, :velx, :vely, :velz)

"""
    fields(type::IDType)

The names of the fields [`read_solution`](@ref) returns for `type`, in the
order of the C interface: the lapse `alpha`, the shift `betax` … `betaz`,
the 3-metric `gxx` … `gzz`, and the extrinsic curvature `kxx` … `kzz`; for
`NS`, `BNS` and `BHNS` also the rest-mass density `rho`, the specific
internal energy `eps`, the pressure `press`, and the Eulerian 3-velocity
`velx` … `velz`.
"""
fields(type::IDType) = type in (BH, BBH) ? VACUUM_FIELDS : (VACUUM_FIELDS..., MATTER_FIELDS...)

"""
    FUKAError(msg)

An error reported by FUKA's C interface, or found while reading a `.info`
file with [`read_info`](@ref).
"""
struct FUKAError <: Exception
    msg::String
end
Base.showerror(io::IO, e::FUKAError) = print(io, "FUKAError: ", e.msg)

"""
    FUKA.home_kadath()

The directory FUKA calls `HOME_KADATH`, where it looks for EOS tables (in
`eos`) and keeps solutions of isolated compact objects (in `COs`): the
environment variable `HOME_KADATH` if it is set, otherwise a scratch
directory with the EOS tables that come with FUKA.
"""
function home_kadath()
    haskey(ENV, "HOME_KADATH") && return ENV["HOME_KADATH"]
    dir = @get_scratch!("home_kadath")
    eos = joinpath(dir, "eos")
    if !isdir(eos)
        # Copy and rename, since several MPI processes may be doing this at once
        tmp = mktempdir(dir)
        cp(joinpath(FUKA_jll.artifact_dir, "share", "fuka", "eos"), joinpath(tmp, "eos"))
        try
            mv(joinpath(tmp, "eos"), eos)
        catch
            isdir(eos) || rethrow()
        end
        rm(tmp; recursive=true)
    end
    mkpath(joinpath(dir, "COs"))
    return dir
end

"""
    read_solution(type::IDType, info_file::AbstractString, x, y, z;
                  interpolation_offset=0.0, interp_order=8, delta_r_rel=0.3)

Evaluate the FUKA solution described by `info_file`, the path of its `.info`
file, at the points with Cartesian coordinates `x`, `y`, `z` (arrays of the
same shape). The `.dat` file of the same name must be next to it. Returns a
`NamedTuple` with one array per field (see [`fields`](@ref)), each of the
same shape as `x`.

Units are those of FUKA: ``G = c = M_\\odot = 1``. The values are those that
KadathImporter gives the Einstein Toolkit, which however then sets the
shift to zero. Outside the stars `rho`, `eps` and `press` are zero.

The origin is the centre of mass for a binary, and the centre of a single
object.

Points inside a black hole (`BH`, `BBH`, `BHNS`) are filled by
extrapolating with order `interp_order` from radial points at
`(1 + interpolation_offset) * (1 + j * delta_r_rel)` times the horizon
radius; the defaults are KadathImporter's.

A bare EOS file name in the `.info` file refers to the directory `eos` in
[`FUKA.home_kadath()`](@ref FUKA.home_kadath).

Each call reads the files again, so pass all points at once. Calls are
serialized, and FUKA keeps global state (the EOS), so only one solution can
be read at a time.
"""
function read_solution(type::IDType, info_file::AbstractString,
                       x::AbstractArray{<:Real}, y::AbstractArray{<:Real}, z::AbstractArray{<:Real};
                       interpolation_offset::Real=0.0, interp_order::Integer=8, delta_r_rel::Real=0.3)
    size(x) == size(y) == size(z) ||
        throw(DimensionMismatch("x, y and z have different sizes: $(size(x)), $(size(y)), $(size(z))"))
    npoints = length(x)
    names = fields(type)
    out = Matrix{Float64}(undef, npoints, length(names))
    err = zeros(UInt8, 1024)
    xs, ys, zs = (Vector{Float64}(vec(a)) for a in (x, y, z))
    rc = withenv("HOME_KADATH" => home_kadath()) do
        @ccall libfuka.fuka_export(type::Cint, info_file::Cstring, npoints::Int64,
                                   xs::Ptr{Cdouble}, ys::Ptr{Cdouble}, zs::Ptr{Cdouble},
                                   interpolation_offset::Cdouble, interp_order::Cint, delta_r_rel::Cdouble,
                                   out::Ptr{Cdouble}, err::Ptr{UInt8}, length(err)::Csize_t)::Cint
    end
    rc == 0 || throw(FUKAError(GC.@preserve err unsafe_string(pointer(err))))
    return NamedTuple{names}(ntuple(f -> reshape(out[:, f], size(x)), length(names)))
end

"""
    read_info(info_file::AbstractString) -> NamedTuple
    read_info(io::IO) -> NamedTuple

Read the `.info` file of a FUKA solution (or a FUKA configuration file),
and return its contents as a `NamedTuple`, nested as the file is. For
example, for a binary neutron star

```julia
info = read_info("BNS_TOTAL.togashi.30.6.0.0.2.8.q1.r09.info")
info.binary.distance        # 30.6
info.binary.ns1.madm        # 1.4
info.binary.ns1.eosfile     # "togashi.lorene"
info.fields.lapse           # true
```

Numbers become `Float64` (also e.g. `res`, as FUKA stores them), `on`
and `off` become `true` and `false`, and other values stay `String`s. A
block, even an empty one, becomes a `NamedTuple`. All values in the block
`metadata` stay `String`s, since a git hash can look like a number.

The blocks depend on the type of solution: e.g. `binary` contains `ns1`
and `ns2` for `BNS`, `bh1` and `bh2` for `BBH`, and `ns1` and `bh2` for
`BHNS`; a single object is in `ns` or `bh`. The masses `madm`, `mch` etc.
of the objects in a binary are those of the objects in isolation.

A bare EOS file name (`eosfile`) refers to the directory `eos` in
[`FUKA.home_kadath()`](@ref FUKA.home_kadath); see
[`FUKA.eos_path`](@ref).

The file is a Boost property tree in the INFO format, which is read as
Boost does, except that `#include` is not supported, and that a key
cannot appear twice in a block nor have both a value and a block. Errors
are reported as [`FUKAError`](@ref)s.
"""
read_info(info_file::AbstractString) = open(io -> parse_info(io, info_file), info_file)
read_info(io::IO) = parse_info(io, "input")

"""
    FUKA.eos_path(eosfile::AbstractString)

The path of the EOS table `eosfile` (e.g. `read_info(file).ns.eosfile`) as
FUKA finds it: a bare file name refers to the directory `eos` in
[`FUKA.home_kadath()`](@ref FUKA.home_kadath), other paths are returned
unchanged.
"""
eos_path(eosfile::AbstractString) = isempty(dirname(eosfile)) ? joinpath(home_kadath(), "eos", eosfile) : eosfile

# A node of a Boost property tree as read from an INFO file
mutable struct InfoNode
    const line::Int                                 # where the key is, for error messages
    data::String
    const children::Vector{Pair{String,InfoNode}}
    block::Bool                                     # whether there is a (possibly empty) block
end
InfoNode(line) = InfoNode(line, "", Pair{String,InfoNode}[], false)

# The parser follows Boost's (boost/property_tree/detail/info_parser_read.hpp)
# and works on one line at a time, as a vector of characters. A line ends at
# a `;`, which starts a comment, except in a quoted string.
isinfospace(c::Char) = isascii(c) && isspace(c)
skip_space(cs, i) = (while i <= length(cs) && isinfospace(cs[i]); i += 1; end; i)
at_end(cs, i) = i > length(cs) || cs[i] == ';'

const INFO_ESCAPES = Dict('0' => '\0', 'a' => '\a', 'b' => '\b', 'f' => '\f', 'n' => '\n', 'r' => '\r',
                          't' => '\t', 'v' => '\v', '"' => '"', '\'' => '\'', '\\' => '\\')

function expand_escapes(cs, perr)
    buf = IOBuffer()
    i = 1
    while i <= length(cs)
        if cs[i] == '\\'
            i += 1
            i <= length(cs) || perr("character expected after backslash")
            haskey(INFO_ESCAPES, cs[i]) || perr("unknown escape sequence \\$(cs[i])")
            print(buf, INFO_ESCAPES[cs[i]])
        else
            print(buf, cs[i])
        end
        i += 1
    end
    return String(take!(buf))
end

# An unquoted key or value: up to the next space or `;`
function read_word(cs, i, perr)
    i = start = skip_space(cs, i)
    while !at_end(cs, i) && !isinfospace(cs[i])
        i += 1
    end
    return expand_escapes(view(cs, start:(i - 1)), perr), i
end

# A quoted string. If `cont`, a `\` after it continues the value with the
# next line's string. Returns the string, the next index, and whether the
# value continues.
function read_string(cs, i, cont, perr)
    i = skip_space(cs, i)
    i <= length(cs) && cs[i] == '"' || perr("expected \"")
    i = start = i + 1
    escaped = false
    while i <= length(cs) && (escaped || cs[i] != '"')
        escaped = !escaped && cs[i] == '\\'
        i += 1
    end
    i <= length(cs) || perr("unexpected end of line in a quoted string")
    str = expand_escapes(view(cs, start:(i - 1)), perr)
    i = skip_space(cs, i + 1)
    i <= length(cs) && cs[i] == '\\' || return str, i, false
    cont || perr("unexpected \\")
    i = skip_space(cs, i + 1)
    at_end(cs, i) || perr("expected end of line after \\")
    return str, i, true
end

function parse_info(io::IO, name::AbstractString)
    root = InfoNode(0)
    root.block = true
    stack = [root]
    last = nothing      # the node that a `{` opens a block of
    state = :key        # what comes next: :key, :data or :data_cont
    line = 0
    perr(msg) = throw(FUKAError("$name:$line: $msg"))
    for str in eachline(io)
        line += 1
        cs = collect(str)
        i = skip_space(cs, 1)
        if i <= length(cs) && cs[i] == '#'
            directive, _ = read_word(cs, i + 1, perr)
            perr(directive == "include" ? "#include is not supported" : "unknown directive #$directive")
        end
        while true
            i = skip_space(cs, i)
            if at_end(cs, i)
                state === :data && (state = :key)
                break
            end
            c = cs[i]
            if state === :data_cont
                c == '"' || perr("expected \" after \\ in the previous line")
                str, i, more = read_string(cs, i, true, perr)
                last.data *= str
                state = more ? :data_cont : :key
            elseif c == '{'
                last === nothing && perr("unexpected {")
                last.block = true
                push!(stack, last)
                last = nothing
                state = :key
                i += 1
            elseif c == '}'
                length(stack) > 1 || perr("unmatched }")
                pop!(stack)
                last = nothing
                state = :key
                i += 1
            elseif state === :key
                key, i = c == '"' ? read_string(cs, i, false, perr) : read_word(cs, i, perr)
                last = InfoNode(line)
                push!(stack[end].children, key => last)
                state = :data
            else    # state === :data
                if c == '"'
                    last.data, i, more = read_string(cs, i, true, perr)
                else
                    last.data, i = read_word(cs, i, perr)
                    more = false
                end
                state = more ? :data_cont : :key
            end
        end
    end
    length(stack) == 1 || perr("unmatched {")
    return info_value(root, name)
end

function info_value(node::InfoNode, name; strings::Bool=false)
    if !node.block && isempty(node.children)
        strings && return node.data
        node.data == "on" && return true
        node.data == "off" && return false
        x = tryparse(Float64, node.data)
        return x === nothing ? node.data : x
    end
    isempty(node.data) || throw(FUKAError("$name:$(node.line): a key with both a value and a block is not supported"))
    keys = first.(node.children)
    for (n, key) in enumerate(keys)
        key in view(keys, 1:(n - 1)) &&
            throw(FUKAError("$name:$(node.children[n][2].line): key $key appears twice in a block"))
    end
    vals = (info_value(child, name; strings=strings || key == "metadata") for (key, child) in node.children)
    return NamedTuple{Tuple(Symbol.(keys))}(Tuple(vals))
end

"""
    FUKA.PROGRAMS

The names of FUKA's programs: a solver `fuka_<type>_solve` and a reader
`fuka_<type>_reader` for each type of initial data, and
`fuka_ns_diffrot_setup_from_iso`.
"""
const PROGRAMS = [[["fuka_$(type)_solve", "fuka_$(type)_reader"]
                   for type in ["bbh", "bh", "bhns", "bns", "bns_headon", "ns", "ns_diffrot", "ns_isotropic"]]...;
                  "fuka_ns_diffrot_setup_from_iso"]

"""
    FUKA.run_program(program::AbstractString, args) -> Int

Run the FUKA program `program` (see [`FUKA.PROGRAMS`](@ref)) with the
command-line arguments `args`, and return its exit code. Its `HOME_KADATH`
is [`FUKA.home_kadath()`](@ref). It uses OpenBLAS unless the environment
variable `LBT_DEFAULT_LIBS` names another BLAS library, and one thread per
process unless `OMP_NUM_THREADS` is set.

The programs are MPI programs. To run one in parallel, run this through
the `mpiexec` of the MPI implementation that `FUKA_jll` uses, e.g. MPI.jl's
`mpiexecjl`.
"""
function run_program(program::AbstractString, args::AbstractVector{<:AbstractString})
    program in PROGRAMS || throw(ArgumentError("unknown FUKA program: $program"))
    exe = getproperty(FUKA_jll, Symbol(program))()
    lbt = get(ENV, "LBT_DEFAULT_LIBS", OpenBLAS32_jll.libopenblas_path)
    # MUMPS is multi-threaded, and FUKA expects one thread per MPI process
    omp = get(ENV, "OMP_NUM_THREADS", "1")
    proc = run(ignorestatus(addenv(`$exe $args`, "HOME_KADATH" => home_kadath(), "LBT_DEFAULT_LIBS" => lbt,
                                   "OMP_NUM_THREADS" => omp)))
    # Report death by a signal as a shell does
    return proc.termsignal == 0 ? proc.exitcode : 128 + proc.termsignal
end

# The entry points of the apps (see `[apps]` in Project.toml), one per program
@static if isdefined(Base, Symbol("@main"))
    for program in PROGRAMS
        @eval module $(Symbol(program))
            using ..FUKA: run_program
            function (@main)(args)
                return run_program($program, args)
            end
        end
    end
end

end
