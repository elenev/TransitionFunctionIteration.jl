# The intermediary asset pricing model, examples/intermedap.jl, runs as shipped

module IntermediaryExample
    using Logging
    with_logger(NullLogger()) do
        include(joinpath(@__DIR__, "..", "examples", "intermedap.jl"))
    end
end

@testset "intermediary example" begin
    out = Base.invokelatest(getglobal, IntermediaryExample, :out)
    @test !any(isnan, out.simseries.Y_gr)             # the growth rates have their earlier period
    @test :p in propertynames(out.simseries)          # used to normalize the equation errors
    @test all(<(1e-2), out.errstats.data[:, 1])       # mean errors
end
