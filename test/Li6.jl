@testset "li6" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li6.txt"), BigFloat)

    for (T, atol, rtol) in ((Float64, 0, 16*eps(Float64)),
                            (Float32, 2*nextfloat(0.0f0), 2*eps(Float32)), # some values are subnormal
                            (Float16, 1e-2, 1e-2))
        test_function_on_data(PolyLog.li6, map(Complex{T}, cmpl_data), atol, rtol)
    end

    # types other than Float16, Float32, Float64 call li(6, z);
    # only every 100th complex point, because li(6, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        # some reference values are accurate to only ~38 digits,
        # e.g. Li6(-1e-18 + 1e-40i)
        test_function_on_data(PolyLog.li6, cmpl_data[1:100:end, :], 128*eps(BigFloat), 128*eps(BigFloat))
        @test typeof(PolyLog.li6(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li6(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
    end

    test_signed_zeros(PolyLog.li6)

    zeta6 = 1.0173430619844491
    test_value_for_types(PolyLog.li6, 1, zeta6, complex=true)
end
