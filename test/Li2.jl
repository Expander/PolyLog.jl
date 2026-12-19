using Base.MPFR: ROUNDING_MODE

# Accelerated series expansion of Li2(x) for x with |x| < 1
# from [Ginsberg, Zaborowski, "The Dilogarithm Function of a Real Argument"]
function li2_accel(x::T)::T where T
    x2 = x*x
    fx = 4*x
    sum = fx*x2/36
    xn = 4*x2*x2

    for k in 2:typemax(Int64)
        tk = oftype(x, k)
        term = xn/(tk*(tk + one(x))*(tk + oftype(x, 2)))^2
        !isfinite(term) && break
        old_sum = sum
        sum += term
        sum == old_sum && break
        xn *= x
    end

    (sum + fx + oftype(x, 23//4)*x2 + 3*(1 - x2)*log1p(-x))/(1 + fx + x2)
end


# Li2 from MPFR
function li2_mpfr(x::BigFloat)::BigFloat
    z = BigFloat()
    ccall((:mpfr_li2, PolyLog.libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Int32), z, x, ROUNDING_MODE[])
    return z
end


function filter_small(data, limit)
    z1 = [data[i,1] for i in 1:size(data,1) if abs2(data[i,1]) < limit]
    z2 = [data[i,2] for i in 1:size(data,1) if abs2(data[i,1]) < limit]
    hcat(z1, z2)
end


@testset "li2" begin
    cmpl_data = read_from(joinpath(@__DIR__, "data", "Li2.txt"), BigFloat)
    real_data = filter_real(cmpl_data)
    cmpl_data_less_1 = filter_small(cmpl_data, 0.99)
    real_data_less_1 = filter_small(real_data, 0.99)

    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        ep = 30*eps(BigFloat)
        test_function_on_data(PolyLog.li2  , cmpl_data, ep, ep)
        test_function_on_data(li2_accel    , cmpl_data_less_1, ep, ep)
        ep = 10*eps(BigFloat)
        test_function_on_data(PolyLog.reli2, real_data, ep, ep)
        test_function_on_data(li2_mpfr     , real_data, ep, ep)
        test_function_on_data(li2_accel    , real_data_less_1, ep, ep)
    end

    test_function_on_data(PolyLog.li2  , map(ComplexF64, cmpl_data), 1e-14, 1e-14)
    # limited by the rounding of x close to 1, where Li2 has an infinite slope
    test_function_on_data(PolyLog.reli2, map(Float64   , real_data), 0, 16*eps(Float64))

    test_function_on_data(PolyLog.li2  , map(ComplexF32, cmpl_data), 1e-6, 1e-6)
    test_function_on_data(PolyLog.reli2, map(Float32   , real_data), 0, 4*eps(Float32))

    test_function_on_data(PolyLog.li2  , filter_ComplexF16(map(ComplexF16, cmpl_data)), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli2, map(Float16, real_data), 0, 2*eps(Float16))

    test_function_on_data(li2_accel, map(ComplexF64, cmpl_data_less_1), 1e-14, 1e-14)
    test_function_on_data(li2_accel, map(Float64   , real_data_less_1), 1e-14, 1e-14)

    test_function_on_data(li2_accel, map(ComplexF32, cmpl_data_less_1), 1e-6, 1e-6)
    test_function_on_data(li2_accel, map(Float32   , real_data_less_1), 1e-6, 1e-6)

    test_function_on_data(li2_accel, filter_ComplexF16(map(ComplexF16, cmpl_data_less_1)), 1e-2, 1e-2)
    test_function_on_data(li2_accel, map(Float16, real_data_less_1), 1e-2, 1e-2)

    # reli2 in all intervals with different approximations
    for (x, ref) in ((-5.0  , -2.7492791260608085    ),
                     (-1.5  , -1.1473806603755707    ),
                     (-0.9  , -0.7521631792172616    ),
                     (-0.7  , -0.6051584023377052    ),
                     (-0.5  , -0.4484142069236462    ),
                     (-0.3  , -0.2800743337595829    ),
                     (-0.1  , -0.09760523522932159   ),
                     (-0.001, -0.0009997501110486512 ),
                     ( 0.001,  0.001000250111173651  ),
                     ( 0.1  ,  0.10261779109939113   ),
                     ( 0.25 ,  0.2676526390827326    ),
                     ( 0.4  ,  0.4492829744712817    ),
                     ( 0.49 ,  0.5684384438966669    ),
                     ( 0.51 ,  0.5961653613779507    ),
                     ( 0.6  ,  0.7275863077163334    ),
                     ( 0.7  ,  0.8893776242860386    ),
                     ( 1.5  ,  2.37439527027248      ),
                     ( 1.9  ,  2.4647233024895914    ))
        @test PolyLog.reli2(x) ≈ ref rtol=2*eps(Float64)
        @test PolyLog.reli2(Float32(x)) ≈ PolyLog.reli2(big(Float32(x))) rtol=eps(Float32)
    end

    # test signbit for 0.0 and -0.0 arguments
    for T in (Float16, Float32, Float64, BigFloat)
        @test  signbit(PolyLog.reli2(T(-0.0)))
        @test !signbit(PolyLog.reli2(T( 0.0)))
        @test  signbit(real(PolyLog.li2(T(-0.0))))
        @test !signbit(imag(PolyLog.li2(T(-0.0))))
        @test !signbit(real(PolyLog.li2(T( 0.0))))
        @test !signbit(imag(PolyLog.li2(T( 0.0))))
        @test !signbit(real(PolyLog.li2(Complex{T}(0.0, 0.0))))
        @test !signbit(imag(PolyLog.li2(Complex{T}(0.0, 0.0))))
        @test  signbit(real(PolyLog.li2(Complex{T}(-0.0, 0.0))))
        @test !signbit(imag(PolyLog.li2(Complex{T}(-0.0, 0.0))))
        @test !signbit(real(PolyLog.li2(Complex{T}(0.0, -0.0))))
        @test  signbit(imag(PolyLog.li2(Complex{T}(0.0, -0.0))))
        @test  signbit(real(PolyLog.li2(Complex{T}(-0.0, -0.0))))
        @test  signbit(imag(PolyLog.li2(Complex{T}(-0.0, -0.0))))
    end

    zeta2 = 1.6449340668482264

    @test PolyLog.reli2(1.0) == zeta2
    @test PolyLog.reli2(1.0f0) ≈ zeta2
    @test PolyLog.reli2(Float16(1.0)) ≈ zeta2
    @test PolyLog.reli2(1//1) == zeta2
    @test PolyLog.reli2(1) ≈ zeta2

    @test PolyLog.li2(1.0) == zeta2
    @test PolyLog.li2(1.0f0) ≈ zeta2
    @test PolyLog.li2(Float16(1.0)) ≈ zeta2
    @test PolyLog.li2(1//1) == zeta2
    @test PolyLog.li2(1) ≈ zeta2

    @test PolyLog.li2(1.0 + 0.0im) == zeta2
    @test PolyLog.li2(1.0f0 + 0.0f0im) ≈ zeta2
    @test PolyLog.li2(ComplexF16(1.0 + 0.0im)) ≈ zeta2
    @test PolyLog.li2(1//1 + 0//1im) ≈ zeta2
    @test PolyLog.li2(1 + 0im) ≈ zeta2

    @test real(PolyLog.li2(-1.08371e-08 + 1.32716e-24*im)) == -1.0837099970639316e-08
    @test imag(PolyLog.li2(-1.08371e-08 + 1.32716e-24*im)) ==  1.3271599928087172e-24

    # test value close to zero
    @test real(PolyLog.li2(4.831285545908206e-6 + 0.004396919500211628im)) ≈ -1.94166578202937687444628936853e-9 rtol=1e-12
    @test imag(PolyLog.li2(4.831285545908206e-6 + 0.004396919500211628im)) ≈  0.00439692067657240512726530759719387623 rtol=1e-14

    # test value that causes overflow if squared
    @test PolyLog.li2(1e300 + 1im) ≈ -238582.12510339421 + 2170.13532372464im rtol=eps(Float64)
    @test PolyLog.li2(1.0 + 1e300im) ≈ -238585.82620504462 + 1085.06766186232im rtol=eps(Float64)

    # |z|^2 overflows: must not select the 1 - z reflection
    @test PolyLog.li2(1e308 + 1.0im) ≈ -251476.34130807768 + 2228.0055990239632im rtol=4*eps(Float64)
    @test PolyLog.li2(1.7e308 - 1e5im) ≈ -251852.80163509981 - 2229.6726168392873im rtol=4*eps(Float64)
    @test PolyLog.li(2, 1e308 + 1.0im) ≈ -251476.34130807768 + 2228.0055990239632im rtol=4*eps(Float64)
    @test PolyLog.li2(ComplexF32(3f38 + 1im)) ≈ ComplexF32(-3921.4106767090691 + 278.33519996701087im) rtol=4*eps(Float32)

    # infinite arguments
    @test PolyLog.reli2(Inf) == -Inf
    @test PolyLog.reli2(-Inf) == -Inf
    @test PolyLog.reli2(BigFloat(-Inf)) == -Inf
    @test PolyLog.li2(Complex(-Inf, 0.0)) == Complex(-Inf, 0.0)
    @test PolyLog.li2(Complex(Inf, 0.0)) == Complex(-Inf, 0.0)
    @test PolyLog.li2(Complex(1.0, Inf)) == Complex(-Inf, 0.0)
    @test PolyLog.li2(Complex(BigFloat(-Inf), 0)) == Complex(-Inf, 0)
    @test isnan(PolyLog.li2(Complex(NaN, 1.0)))
end
