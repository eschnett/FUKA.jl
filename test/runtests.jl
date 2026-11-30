using Downloads
using FUKA
using SHA
using TOML
using Test

# Example solutions that come with FUKA v2.3 (codes/PythonTools/Example_id)
const example_url = "https://bitbucket.org/fukaws/fuka/raw/f8ee3c7795911e1363358bf155c70f649c100fb5/codes/PythonTools/Example_id"
const examples = Dict(
    "converged_BH_TOTAL_BC.0.5.0.0.09" =>
        ("38dccab4aa18568e00d3e3afcf12fc1ed359d35b8c3dae3842746f4b709758ac",
         "0257790daa8030cf50a45928d6e846f7488918cc2c81f7d4cf228d99b242b155"),
    "converged_BBH_TOTAL_BC.10.0.0.1.q1.0.0.09" =>
        ("a4ca732230706d87930d449b41a580152d4fb1bfb3cf2198b303529515ab5d0d",
         "1c8b4c401d2c8e57d9062e3b0a84f818ef78ec562ce36f966769727e89247181"),
    "converged_NS_TOTAL_BC.togashi.2.23.-0.4.0.11" =>
        ("4f52561a3325711f0b55ccabc218c6917381da1ebec6dfa7b0f0aa613926e415",
         "6961d7034f5c38bce375ef339715778017634b1dc20c67efbf335e2e2e4bd853"),
    "NS_TOTAL_BC.gam2.1.4.0.6.0.09" =>
        ("22b3a0d1a17bea404b2a3dabc7c20d95c630139cfa00425b95c8f986e7571d30",
         "257903688a6ffe6044a006010f230c4147f5cf091f4fb2b251ea43b933767f56"),
    "BNS_TOTAL.togashi.30.6.0.0.2.8.q1.0.0.09" =>
        ("18ebd2439f7d9b0885b7187cf345a4b69f24b5298cf6025417886b0e6905c291",
         "2e2fb2931236f0b3e7126208118d1b826d61fcd7e548ece5de9d07aaa67f4003"),
    "converged_BHNS_ECC_RED.togashi.35.0.6.0.52.3.6.q0.487603.0.1.11" =>
        ("67b75e66022dd7b4735cdfbcc3a8538270c2750e9f417e5f944bbf8f2ebbf7b1",
         "54eb20eb646db4be507264fa30ea112d50dad95ff98b1914bfcdb28faaae5240"),
)

const datadir = mktempdir()
for (stem, sums) in examples, (ext, sum) in zip((".info", ".dat"), sums)
    path = joinpath(datadir, stem * ext)
    Downloads.download("$example_url/$stem$ext", path)
    @assert bytes2hex(open(sha256, path)) == sum "checksum mismatch for $stem$ext"
end
# Upstream converted this example's .dat file to the current format (commit
# b45b688), but its .info file still says it has the old one. Reported to
# the maintainer by email.
let path = joinpath(datadir, "BNS_TOTAL.togashi.30.6.0.0.2.8.q1.0.0.09.info")
    write(path, replace(read(path, String), "old_initial_data on" => "old_initial_data off"))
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
        sol = read_solution(BH, example("converged_BH_TOTAL_BC.0.5.0.0.09"), xaxis(r)...)
        check_common(sol, BH)
        # Far away, Schwarzschild in isotropic coordinates
        @test sol.gxx ≈ (@. (1 + M / 2r)^4) rtol = 1e-4
        @test sol.alpha ≈ (@. (1 - M / 2r) / (1 + M / 2r)) rtol = 1e-4
        @test all(abs.(sol.kxx) .< 1e-3)

        # The output has the shape of the input, also inside the horizon
        x = [-2.0 -0.1 0.0; 0.3 1.0 5.0]
        y = fill(0.2, size(x))
        z = zeros(size(x))
        sol2 = read_solution(BH, example("converged_BH_TOTAL_BC.0.5.0.0.09"), x, y, z)
        check_common(sol2, BH)
        @test size(sol2.alpha) == size(x)
        # The lapse of a non-spinning black hole is spherically symmetric
        sol3 = read_solution(BH, example("converged_BH_TOTAL_BC.0.5.0.0.09"), y, x, z)
        @test sol3.alpha ≈ sol2.alpha rtol = 1e-8
        # Repeated calls give the same result
        sol4 = read_solution(BH, example("converged_BH_TOTAL_BC.0.5.0.0.09"), x, y, z)
        @test sol4 == sol2
    end

    @testset "BBH" begin
        r = range(-40, 40; length=81)
        sol = read_solution(BBH, example("converged_BBH_TOTAL_BC.10.0.0.1.q1.0.0.09"),
                            collect(r), zeros(length(r)), fill(0.3, length(r)))
        check_common(sol, BBH)
        @test all(sol.gxx .> 1)
        @test all(0 .< sol.alpha .< 1)
        # Equal masses: symmetric under rotation by π about the z axis
        @test sol.gxx ≈ reverse(sol.gxx) rtol = 1e-6
        @test sol.alpha ≈ reverse(sol.alpha) rtol = 1e-6
    end

    @testset "NS $(eos)" for (eos, stem) in [("tabulated", "converged_NS_TOTAL_BC.togashi.2.23.-0.4.0.11"),
                                              ("polytrope", "NS_TOTAL_BC.gam2.1.4.0.6.0.09")]
        r = [0.0, 1.0, 3.0, 100.0]
        sol = read_solution(NS, example(stem), xaxis(r)...)
        check_common(sol, NS)
        @test sol.rho[1] > sol.rho[2] > 0
        @test sol.press[1] > 0 && sol.eps[1] > 0
        @test sol.rho[end] == sol.press[end] == sol.eps[end] == 0
    end

    @testset "BNS" begin
        r = range(-40, 40; length=161)
        sol = read_solution(BNS, example("BNS_TOTAL.togashi.30.6.0.0.2.8.q1.0.0.09"), xaxis(r)...)
        check_common(sol, BNS)
        # Two stars, none between them at the centre of mass, none far away
        @test count(>(0), sol.rho[r .< 0]) > 0 && count(>(0), sol.rho[r .> 0]) > 0
        @test sol.rho[findfirst(==(0), r)] == 0
        @test sol.rho[1] == sol.rho[end] == 0
    end

    @testset "BHNS" begin
        # Away from the black hole's centre, where FUKA's extrapolation is undefined
        r = range(-40.25, 40.25; length=162)
        sol = read_solution(BHNS, example("converged_BHNS_ECC_RED.togashi.35.0.6.0.52.3.6.q0.487603.0.1.11"),
                            collect(r), fill(0.3, length(r)), zeros(length(r)))
        check_common(sol, BHNS)
        @test count(>(0), sol.rho) > 0
        @test sol.rho[1] == sol.rho[end] == 0
    end

    @testset "read_info" begin
        # Every example, and what FUKA reads from it
        blocks = Dict(BH => (:bh,), NS => (:ns,), BBH => (:bh1, :bh2), BNS => (:ns1, :ns2), BHNS => (:ns1, :bh2))
        for (type, stem) in [(BH, "converged_BH_TOTAL_BC.0.5.0.0.09"),
                             (BBH, "converged_BBH_TOTAL_BC.10.0.0.1.q1.0.0.09"),
                             (NS, "converged_NS_TOTAL_BC.togashi.2.23.-0.4.0.11"),
                             (NS, "NS_TOTAL_BC.gam2.1.4.0.6.0.09"),
                             (BNS, "BNS_TOTAL.togashi.30.6.0.0.2.8.q1.0.0.09"),
                             (BHNS, "converged_BHNS_ECC_RED.togashi.35.0.6.0.52.3.6.q0.487603.0.1.11")]
            info = read_info(example(stem))
            single = type in (BH, NS)
            @test keys(info) == (single ? blocks[type][1] : :binary, :fields, :stages, :sequence_controls,
                                 :sequence_settings)
            objects = single ? info : info.binary
            @test Set(keys(objects)) ⊇ Set(blocks[type])
            @test all(isfile(FUKA.eos_path(objects[b].eosfile)) for b in blocks[type] if startswith(string(b), "ns"))
            @test info.fields.lapse === true
            @test info.sequence_settings.solver_max_iterations isa Float64
        end

        info = read_info(example("BNS_TOTAL.togashi.30.6.0.0.2.8.q1.0.0.09"))
        @test info.binary.distance === 30.6
        @test info.binary.global_omega === 0.0087828146808572524
        @test abs(info.binary.com) < 1e-10 && abs(info.binary.comy) < 1e-10
        @test info.binary.ns1.madm === info.binary.ns2.madm === 1.4
        @test info.binary.ns1.mb ≈ 1.5535246159351981
        @test info.binary.ns1.eosfile == "togashi.lorene"
        @test info.binary.ns1.eostype == "Cold_Table"
        @test info.sequence_controls.old_initial_data === false    # patched above
        @test open(read_info, example("BNS_TOTAL.togashi.30.6.0.0.2.8.q1.0.0.09")) == info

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
                @test FUKA.run_program("fuka_bh_reader", [example("converged_BH_TOTAL_BC.0.5.0.0.09")]) == 0
            end
        end
        @test_throws ArgumentError FUKA.run_program("ls", String[])
    end

    @testset "errors" begin
        @test_throws FUKAError read_solution(BH, joinpath(datadir, "nonexistent.info"), xaxis([1.0])...)
        @test_throws FUKAError read_solution(BH, joinpath(datadir, "converged_BH_TOTAL_BC.0.5.0.0.09.dat"),
                                             xaxis([1.0])...)
        @test_throws DimensionMismatch read_solution(BH, example("converged_BH_TOTAL_BC.0.5.0.0.09"),
                                                     [1.0], [1.0, 2.0], [1.0])
    end
end
