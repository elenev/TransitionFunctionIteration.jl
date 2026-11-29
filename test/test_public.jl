# Names that are public without being exported

@testset "public names" begin
    used = (:bounds, :normalize_fx_errors, :PositiveBounded, :cobb_douglas, :growth_rate,
            :apply_function_to_variables, :to_portable, :migrate_irf!, :SolutionMethod)
    @test all(n -> Base.ispublic(TFI, n) && !Base.isexported(TFI, n), used)
    @test all(n -> isdefined(TFI, n), names(TFI))
    @test all(n -> isdefined(TFI.Transformations, n), names(TFI.Transformations))
    @test Base.ispublic(TFI.Transformations, :RatioPct)
    internal = (:extract_moment_values, :transformation, :compare_transformation, :MomentRows, :threaded_foreach)
    @test !any(n -> Base.ispublic(TFI, n), internal)
end
