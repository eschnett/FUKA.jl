"""
    FUKA

Read initial data computed by [FUKA](https://bitbucket.org/fukaws/fuka)
(Frankfurt University/Kadath initial data) and evaluate it at arbitrary
points. This calls the exporters that the Einstein Toolkit thorn
KadathImporter uses, through the C interface `libfuka` in `FUKA_jll`.

See [`read_solution`](@ref).
"""
module FUKA

using FUKA_jll: FUKA_jll, libfuka

export IDType, BH, BBH, NS, BNS, BHNS
export FUKAError, fields, read_solution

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

An error reported by FUKA's C interface.
"""
struct FUKAError <: Exception
    msg::String
end
Base.showerror(io::IO, e::FUKAError) = print(io, "FUKAError: ", e.msg)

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

Points inside a black hole (`BH`, `BBH`, `BHNS`) are filled by
extrapolating with order `interp_order` from radial points at
`(1 + interpolation_offset) * (1 + j * delta_r_rel)` times the horizon
radius; the defaults are KadathImporter's.

A bare EOS file name in the `.info` file refers to `\$HOME_KADATH/eos`.
Unless the environment variable `HOME_KADATH` is set, this is the
directory of EOS tables that comes with FUKA.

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
    # FUKA splits paths only at '/'; Windows accepts that separator too
    Sys.iswindows() && (info_file = replace(info_file, '\\' => '/'))
    home_kadath = get(ENV, "HOME_KADATH", joinpath(FUKA_jll.artifact_dir, "share", "fuka"))
    rc = withenv("HOME_KADATH" => home_kadath) do
        @ccall libfuka.fuka_export(type::Cint, info_file::Cstring, npoints::Int64,
                                   xs::Ptr{Cdouble}, ys::Ptr{Cdouble}, zs::Ptr{Cdouble},
                                   interpolation_offset::Cdouble, interp_order::Cint, delta_r_rel::Cdouble,
                                   out::Ptr{Cdouble}, err::Ptr{UInt8}, length(err)::Csize_t)::Cint
    end
    rc == 0 || throw(FUKAError(GC.@preserve err unsafe_string(pointer(err))))
    return NamedTuple{names}(ntuple(f -> reshape(out[:, f], size(x)), length(names)))
end

end
