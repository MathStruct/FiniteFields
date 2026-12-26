using Test

# Each file's time is printed as it finishes, so a slow or stuck file shows in the CI log.
const SUITES = [
        ("nimber fields", "nimber.jl"),
        ("nimber fields above GF(256)", "nimber_large.jl"),
        ("fast strategies for the large levels (J2a)", "nimber_fast.jl"),
        ("bulk and array operations (J8)", "bulk.jl"),
        ("constant times array in broadcasts (J8c)", "constmul.jl"),
        ("default strategy of inv", "inv_default.jl"),
        ("smallest field of an element (J9)", "subfield.jl"),
        ("polynomial-basis and Conway fields (J1a)", "conway.jl"),
        ("pseudo-Conway fields from On_2 (J1a)", "pseudo_conway.jl"),
        ("table strategies for small polynomial-basis fields (J1a)", "polytables.jl"),
        ("bulk and array operations for polynomial-basis fields (J1a)", "polybulk.jl"),
        ("inversion strategies (J3)", "inversion.jl"),
        ("rank-encoded fields GF(2^n) in On_2 (J10)", "nimfield.jl"),
        ("rank-encoded bulk operations", "nimbulk.jl"),
        ("dynamic degrees DynNim (J11)", "dynnim.jl"),
        ("trace and norm (J12)", "trace.jl"),
        ("Frobenius and subfield distances (J13)", "frobenius.jl"),
        ("subfield splittings and the transverse gate (J14)", "splitting.jl"),
        ("algebraic normal form and degree (J15)", "anf.jl"),
        ("univariate polynomials over a binary field (J16)", "polynomial.jl"),
        ("printing", "printing.jl"),
    ]

@testset "FiniteFieldArithmetic" begin
    for (name, file) in SUITES
        t = @elapsed @testset "$name" include(file)
        println("  ", rpad(file, 60), round(t; digits = 1), " s")
        flush(stdout)
    end
    @testset "static checks" begin
        t = @elapsed include("aqua.jl")
        println("  ", rpad("aqua.jl", 60), round(t; digits = 1), " s"); flush(stdout)
        t = @elapsed include("jet.jl")
        println("  ", rpad("jet.jl", 60), round(t; digits = 1), " s"); flush(stdout)
    end
end
