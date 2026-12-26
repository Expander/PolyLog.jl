@testset "li3" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li3.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    test_function_on_data(PolyLog.li3  , map(ComplexF64, cmpl_data), 0, 8*eps(Float64))
    test_function_on_data(PolyLog.reli3, map(Float64   , real_data), 0, 2*eps(Float64))

    # some values are subnormal
    test_function_on_data(PolyLog.li3  , map(ComplexF32, cmpl_data), 2*nextfloat(0.0f0), 2*eps(Float32))
    test_function_on_data(PolyLog.reli3, map(Float32   , real_data), 0, 2*eps(Float32))

    test_function_on_data(PolyLog.li3  , filter_ComplexF16(map(ComplexF16, cmpl_data)), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli3, map(Float16, real_data), 0, 2*eps(Float16))

    # types other than Float16, Float32, Float64 call li(3, z) and reli(3, x);
    # only every 100th complex point, because li(3, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        test_function_on_data(PolyLog.li3, cmpl_data[1:100:end, :], 32*eps(BigFloat), 32*eps(BigFloat))
        test_function_on_data(PolyLog.reli3, real_data, 16*eps(BigFloat), 16*eps(BigFloat))
        @test typeof(PolyLog.li3(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li3(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.reli3(BigFloat(0.5))) == BigFloat
    end

    test_signed_zeros(PolyLog.li3, PolyLog.reli3)

    zeta3 = 1.2020569031595943
    test_value_for_types(PolyLog.reli3, 1, zeta3)
    test_value_for_types(PolyLog.li3, 1, zeta3)
    test_value_for_types(PolyLog.li3, 1, zeta3, complex=true)

    @test PolyLog.reli3(0.0) == 0.0
    @test PolyLog.reli3(0.5) == 0.53721319360804020 # (-2*Pi^2*log(2) + 4*log(2)^3 + 21*zeta(3))/24
    @test PolyLog.reli3(-1.0) == -0.90154267736969571 # -3/4*zeta(3)

    @test PolyLog.li3(0.0) == 0.0
    @test PolyLog.li3(0.5) == 0.53721319360804020 # (-2*Pi^2*log(2) + 4*log(2)^3 + 21*zeta(3))/24
    @test PolyLog.li3(-1.0) == -0.90154267736969571 # -3/4*zeta(3)
end
