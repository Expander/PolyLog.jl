@testset "li5" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li5.txt"), BigFloat)

    for (T, atol, rtol) in ((Float64, 0, 16*eps(Float64)),
                            (Float32, 2*nextfloat(0.0f0), 2*eps(Float32)), # some values are subnormal
                            (Float16, 1e-2, 1e-2))
        test_function_on_data(PolyLog.li5, map(Complex{T}, cmpl_data), atol, rtol)
    end

    # types other than Float16, Float32, Float64 call li(5, z);
    # only every 100th complex point, because li(5, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        test_function_on_data(PolyLog.li5, cmpl_data[1:100:end, :], 32*eps(BigFloat), 32*eps(BigFloat))
        @test typeof(PolyLog.li5(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li5(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
    end

    test_signed_zeros(PolyLog.li5)

    zeta5 = 1.0369277551433699
    test_value_for_types(PolyLog.li5, 1, zeta5, complex=true)
end
