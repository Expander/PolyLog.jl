@testset "li4" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li4.txt"), BigFloat)
    real_data = filter_real(cmpl_data)

    test_function_on_data(PolyLog.li4  , map(ComplexF64, cmpl_data), 0, 16*eps(Float64))
    test_function_on_data(PolyLog.reli4, map(Float64   , real_data), 0, 2*eps(Float64))
    test_function_on_data(x -> real(PolyLog.li4(x)), map(Float64, real_data), 0, 2*eps(Float64))

    # some values are subnormal
    test_function_on_data(PolyLog.li4  , map(ComplexF32, cmpl_data), 2*nextfloat(0.0f0), 2*eps(Float32))
    test_function_on_data(PolyLog.reli4, map(Float32   , real_data), 0, 2*eps(Float32))

    test_function_on_data(PolyLog.li4  , map(ComplexF16, cmpl_data), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli4, map(Float16   , real_data), 0, 2*eps(Float16))

    # types other than Float16, Float32, Float64 call li(4, z) and reli(4, x);
    # only every 100th complex point, because li(4, z) is slow for BigFloat
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        test_function_on_data(PolyLog.li4, cmpl_data[1:100:end, :], 32*eps(BigFloat), 32*eps(BigFloat))
        test_function_on_data(PolyLog.reli4, real_data, 16*eps(BigFloat), 16*eps(BigFloat))
        @test typeof(PolyLog.li4(BigFloat(0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.li4(Complex{BigFloat}(0.5, 0.5))) == Complex{BigFloat}
        @test typeof(PolyLog.reli4(BigFloat(0.5))) == BigFloat
    end

    test_signed_zeros(PolyLog.li4, PolyLog.reli4)

    zeta4 = 1.0823232337111382
    test_value_for_types(PolyLog.reli4, 1, zeta4)
    test_value_for_types(PolyLog.li4, 1, zeta4)
    test_value_for_types(PolyLog.li4, 1, zeta4, complex=true)
end
