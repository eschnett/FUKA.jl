using Downloads
using FUKA
using SHA
using TOML
using Test

# Example solutions that come with FUKA (codes/PythonTools/Example_id): those of
# v3.0.0, and one of v2.3 to test reading older files
example_url(commit) = "https://raw.githubusercontent.com/FUKA-ID/fuka/$commit/codes/PythonTools/Example_id"
const v3 = "f8d334cd944748468a04b46fa55ba48c515ff1f4"
const v2 = "f8ee3c7795911e1363358bf155c70f649c100fb5"
const bh = "BH_TOTAL_BC.0.5.0.s0.r09"
const bbh = "BBH_TOTAL_BC.10.0.0.1.q1.r09"
const ns_table = "NS_UNIFORM_ROT.togashi.madm.2.23.chi.-0.4.s0.r11"
const ns_polytrope = "NS_UNIFORM_ROT.gam2.madm.1.4.chi.0.6.s0.r09"
const bns = "BNS_TOTAL.togashi.30.6.0.0.2.8.q1.r09"
const bhns = "BHNS_ECC_RED.togashi.35.0.6.0.52.3.6.q0.487603.o0.00807091.a-3.72074e-05.r11"
const bhns_v2 = "converged_BHNS_ECC_RED.togashi.35.0.6.0.52.3.6.q0.487603.0.1.11"
const examples = [
    (v3, bh, "e14af80021ea2c33fd89434161517daeacb0b95dc4285ec6398f1e73b258a2bc",
     "618e7ad969f05965f84d5b949b844e7a67c906312d08c24b678330ae04b12d83"),
    (v3, bbh, "0a8b4a8b51baa823d2fb0accb5cf7cf331c08e49e7dc56b61f778b4eff2d995d",
     "315771e3cc45ab34f47b38674e39df8ea786f657ad5d5d60770e55c5688e3fac"),
    (v3, ns_table, "2b19d475d51c42f659d569b26f329cf08cdeebf379f4a76b3c3dfa79c5e22792",
     "54578870c0fe13b6e9e1988885dc000edb108282a7d660d5499dfceee8cb7ed2"),
    (v3, ns_polytrope, "b3dda0114da1d28b8fea0ea5ca84ee823d64230786f24cb3d336bff57b34cf1c",
     "4c566952cb0cb64f6f102e6e45e607eb7fdf996d90c00f216f51da5c533a1aba"),
    (v3, bns, "b02930cf586f9dcbae7192372e5fa673d1d7cc78350720e58e3094e62abe0c56",
     "9702bdae9d4e228773a9ab9d9bf3da5b63cfba4b19c06cab98a182b3fc6c6b91"),
    (v3, bhns, "308f333cf05feca0de6dcff41fbd321b0f5c1c018b9f5da75984afc7379c676d",
     "fbae27825aa6b9a16006bd17287a36ebe6d2bae33ed3837a680a1a3bd08d260f"),
    (v2, bhns_v2, "67b75e66022dd7b4735cdfbcc3a8538270c2750e9f417e5f944bbf8f2ebbf7b1",
     "54eb20eb646db4be507264fa30ea112d50dad95ff98b1914bfcdb28faaae5240"),
]

const datadir = mktempdir()
for (commit, stem, sums...) in examples, (ext, sum) in zip((".info", ".dat"), sums)
    path = joinpath(datadir, stem * ext)
    Downloads.download("$(example_url(commit))/$stem$ext", path)
    @assert bytes2hex(open(sha256, path)) == sum "checksum mismatch for $stem$ext"
end
example(stem) = joinpath(datadir, stem * ".info")

# Points along the x axis, at distance r from the origin
xaxis(r) = (collect(Float64, r), zeros(length(r)), zeros(length(r)))

function check_common(sol, type)
    @test keys(sol) == fields(type)
    @test all(all(isfinite, a) for a in values(sol))
    # FUKA's initial data are conformally flat
    @test sol.gxx ≈ sol.gyy ≈ sol.gzz
    @test all(iszero, sol.gxy) && all(iszero, sol.gxz) && all(iszero, sol.gyz)
end

@testset "FUKA" begin
    @testset "fields" begin
        @test length(fields(BH)) == length(fields(BBH)) == 16
        @test length(fields(NS)) == length(fields(BNS)) == length(fields(BHNS)) == 22
        @test fields(NS)[1:16] == fields(BH)
    end

    @testset "BH" begin
        # A non-spinning black hole of mass 0.5 at the origin
        M = 0.5
        r = [20.0, 100.0, 1000.0]
        sol = read_solution(BH, example(bh), xaxis(r)...)
        check_common(sol, BH)
        # Far away, Schwarzschild in isotropic coordinates
        @test sol.gxx ≈ (@. (1 + M / 2r)^4) rtol = 1e-4
        @test sol.alpha ≈ (@. (1 - M / 2r) / (1 + M / 2r)) rtol = 1e-4
        @test all(abs.(sol.kxx) .< 1e-3)

        # The output has the shape of the input, also inside the horizon
        x = [-2.0 -0.1 0.0; 0.3 1.0 5.0]
        y = fill(0.2, size(x))
        z = zeros(size(x))
        sol2 = read_solution(BH, example(bh), x, y, z)
        check_common(sol2, BH)
        @test size(sol2.alpha) == size(x)
        # The lapse of a non-spinning black hole is spherically symmetric
        sol3 = read_solution(BH, example(bh), y, x, z)
        @test sol3.alpha ≈ sol2.alpha rtol = 1e-8
        # Repeated calls give the same result
        sol4 = read_solution(BH, example(bh), x, y, z)
        @test sol4 == sol2
    end

    @testset "BBH" begin
        r = range(-40, 40; length=81)
        sol = read_solution(BBH, example(bbh),
                            collect(r), zeros(length(r)), fill(0.3, length(r)))
        check_common(sol, BBH)
        @test all(sol.gxx .> 1)
        @test all(0 .< sol.alpha .< 1)
        # Equal masses: symmetric under rotation by π about the z axis
        @test sol.gxx ≈ reverse(sol.gxx) rtol = 1e-6
        @test sol.alpha ≈ reverse(sol.alpha) rtol = 1e-6
    end

    @testset "NS $(eos)" for (eos, stem) in [("tabulated", ns_table),
                                              ("polytrope", ns_polytrope)]
        r = [0.0, 1.0, 3.0, 100.0]
        sol = read_solution(NS, example(stem), xaxis(r)...)
        check_common(sol, NS)
        @test sol.rho[1] > sol.rho[2] > 0
        @test sol.press[1] > 0 && sol.eps[1] > 0
        @test sol.rho[end] == sol.press[end] == sol.eps[end] == 0
    end

    @testset "BNS" begin
        r = range(-40, 40; length=161)
        sol = read_solution(BNS, example(bns), xaxis(r)...)
        check_common(sol, BNS)
        # Two stars, none between them at the centre of mass, none far away
        @test count(>(0), sol.rho[r .< 0]) > 0 && count(>(0), sol.rho[r .> 0]) > 0
        @test sol.rho[findfirst(==(0), r)] == 0
        @test sol.rho[1] == sol.rho[end] == 0
    end

    @testset "BHNS $stem" for stem in (bhns, bhns_v2)
        # Away from the black hole's centre, where FUKA's extrapolation is undefined
        r = range(-40.25, 40.25; length=162)
        sol = read_solution(BHNS, example(stem), collect(r), fill(0.3, length(r)), zeros(length(r)))
        check_common(sol, BHNS)
        @test count(>(0), sol.rho) > 0
        @test sol.rho[1] == sol.rho[end] == 0
        # The origin is the centre of mass: the star, whose centre is at y = 0
        # in FUKA's coordinates, is at y = -comy
        comy = read_info(example(stem)).binary.comy
        y = range(-1, 1; length=41)
        xstar = r[argmax(sol.rho)]
        star = read_solution(BHNS, example(stem), fill(xstar, 41), collect(y) .- comy, zeros(41))
        @test star.rho ≈ reverse(star.rho) rtol = 1e-2
    end

    @testset "read_info" begin
        # Every example, and what FUKA reads from it
        blocks = Dict(BH => (:bh,), NS => (:ns,), BBH => (:bh1, :bh2), BNS => (:ns1, :ns2), BHNS => (:ns1, :bh2))
        for (type, stem) in [(BH, bh), (BBH, bbh), (NS, ns_table), (NS, ns_polytrope), (BNS, bns), (BHNS, bhns),
                             (BHNS, bhns_v2)]
            info = read_info(example(stem))
            single = type in (BH, NS)
            @test keys(info) == (single ? blocks[type][1] : :binary, :fields, :stages, :sequence_controls,
                                 :sequence_settings, (stem == bhns_v2 ? () : (:metadata,))...)
            objects = single ? info : info.binary
            @test Set(keys(objects)) ⊇ Set(blocks[type])
            @test all(isfile(FUKA.eos_path(objects[b].eosfile)) for b in blocks[type] if startswith(string(b), "ns"))
            @test info.fields.lapse === true
            @test info.sequence_settings.solver_max_iterations isa Float64
        end

        info = read_info(example(bns))
        @test info.binary.distance === 30.6
        @test info.binary.global_omega === 0.0087778598122770033
        @test abs(info.binary.com) < 1e-10 && abs(info.binary.comy) < 1e-10
        @test info.binary.ns1.madm === info.binary.ns2.madm ≈ 1.4
        @test info.binary.ns1.mb ≈ 1.5549587688620221
        @test info.binary.ns1.eosfile == "togashi.lorene"
        @test info.binary.ns1.eostype == "Cold_Table"
        @test info.sequence_controls.refine === true
        @test info.metadata.fuka_version == "v3.0.0"
        @test open(read_info, example(bns)) == info

        @test FUKA.eos_path("togashi.lorene") == joinpath(FUKA.home_kadath(), "eos", "togashi.lorene")
        @test FUKA.eos_path("/path/to/eos.lorene") == "/path/to/eos.lorene"
        @test FUKA.eos_path("eos/sly4.polytrope") == "eos/sly4.polytrope"

        # The INFO format as Boost reads it
        parsestr(str) = read_info(IOBuffer(str))
        @test parsestr("") == NamedTuple()
        @test parsestr("""
                    ; a comment
                    a 1 ; another comment
                    "b c" "d \\"e\\";f"
                    g "h" \\
                      "i"
                    j { k -2.5e-3 ; inside
                        l off }
                    m
                    {
                        n
                        {
                        }
                    }
                    o
                    "" ""
                    p\\tq inf
                    """) ==
              (; a=1.0, var"b c"="d \"e\";f", g="hi", j=(k=-2.5e-3, l=false), m=(n=NamedTuple(),), o="",
               var""="", Symbol("p\tq") => Inf)

        # In `metadata`, a git hash that looks like a number stays a string
        @test parsestr("metadata {\ngit_hash 1234567\n}\na 1") == (; metadata=(; git_hash="1234567"), a=1.0)

        perr(str) = (try parsestr(str) catch e; e isa FUKAError ? e.msg : rethrow() end)
        @test perr("a {\n") == "input:1: unmatched {"
        @test perr("a 1\n}") == "input:2: unmatched }"
        @test perr("{") == "input:1: unexpected {"
        @test perr("a 1\nb 2\na 3") == "input:3: key a appears twice in a block"
        @test perr("a 1 {\n b 2\n}") == "input:1: a key with both a value and a block is not supported"
        @test perr("#include \"other.info\"") == "input:1: #include is not supported"
        @test perr("#define") == "input:1: unknown directive #define"
        @test perr("a \"b") == "input:1: unexpected end of line in a quoted string"
        @test perr("a \"b\" \\\nc") == "input:2: expected \" after \\ in the previous line"
        @test perr("a \\x") == "input:1: unknown escape sequence \\x"
        bad = joinpath(datadir, "bad.info")
        write(bad, "a 1\n{\n")
        @test_throws FUKAError("$bad:2: unmatched {") read_info(bad)
        @test_throws SystemError read_info(joinpath(datadir, "nonexistent.info"))
    end

    @testset "programs" begin
        apps = TOML.parsefile(joinpath(pkgdir(FUKA), "Project.toml"))["apps"]
        @test Set(keys(apps)) == Set(FUKA.PROGRAMS)
        @test all(apps[p]["submodule"] == p for p in FUKA.PROGRAMS)
        @test isdir(joinpath(FUKA.home_kadath(), "eos"))
        mktempdir() do dir
            cd(dir) do
                # Without arguments, a solver writes its default configuration
                @test FUKA.run_program("fuka_bh_solve", String[]) == 0
                @test isfile("initial_bh.info")
                @test FUKA.run_program("fuka_bh_reader", [example(bh)]) == 0
            end
        end
        @test_throws ArgumentError FUKA.run_program("ls", String[])
    end

    @testset "errors" begin
        @test_throws FUKAError read_solution(BH, joinpath(datadir, "nonexistent.info"), xaxis([1.0])...)
        @test_throws FUKAError read_solution(BH, joinpath(datadir, bh * ".dat"),
                                             xaxis([1.0])...)
        @test_throws DimensionMismatch read_solution(BH, example(bh),
                                                     [1.0], [1.0, 2.0], [1.0])
    end
end
