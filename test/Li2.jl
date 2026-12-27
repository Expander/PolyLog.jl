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

    # the precision is limited by the rounding of z close to 1, see below
    test_function_on_data(PolyLog.li2  , map(ComplexF64, cmpl_data), 0, 16*eps(Float64))
    # close to x = 1 the precision is limited by the rounding of x, because
    # Li2 has an infinite slope there
    near_1 = [abs(x - 1) < 0.01 for x in real_data[:,1]]
    real_data_near_1 = real_data[near_1, :]
    real_data_not_near_1 = real_data[.!near_1, :]
    test_function_on_data(PolyLog.reli2, map(Float64   , real_data_near_1), 0, 16*eps(Float64))
    test_function_on_data(PolyLog.reli2, map(Float64   , real_data_not_near_1), 0, 2*eps(Float64))

    # some values are subnormal
    test_function_on_data(PolyLog.li2  , map(ComplexF32, cmpl_data), 2*nextfloat(0.0f0), 8*eps(Float32))
    test_function_on_data(PolyLog.reli2, map(Float32   , real_data_near_1), 0, 4*eps(Float32))
    test_function_on_data(PolyLog.reli2, map(Float32   , real_data_not_near_1), 0, 2*eps(Float32))

    test_function_on_data(PolyLog.li2  , filter_ComplexF16(map(ComplexF16, cmpl_data)), 1e-2, 1e-2)
    test_function_on_data(PolyLog.reli2, map(Float16, real_data), 0, 2*eps(Float16))

    for (T, tol) in ((Float64, 1e-14), (Float32, 1e-6), (Float16, 1e-2))
        data = map(Complex{T}, cmpl_data_less_1)
        test_function_on_data(li2_accel, T == Float16 ? filter_ComplexF16(data) : data, tol, tol)
        test_function_on_data(li2_accel, map(T, real_data_less_1), tol, tol)
    end

    test_signed_zeros(PolyLog.li2, PolyLog.reli2)

    zeta2 = 1.6449340668482264
    test_value_for_types(PolyLog.reli2, 1, zeta2)
    test_value_for_types(PolyLog.li2, 1, zeta2)
    test_value_for_types(PolyLog.li2, 1, zeta2, complex=true)

    @test real(PolyLog.li2(-1.08371e-08 + 1.32716e-24*im)) == -1.0837099970639316e-08
    @test imag(PolyLog.li2(-1.08371e-08 + 1.32716e-24*im)) ==  1.3271599928087172e-24

    # test value close to zero
    @test real(PolyLog.li2(4.831285545908206e-6 + 0.004396919500211628im)) ≈ -1.94166578202937687444628936853e-9 rtol=1e-12
    @test imag(PolyLog.li2(4.831285545908206e-6 + 0.004396919500211628im)) ≈  0.00439692067657240512726530759719387623 rtol=1e-14

    # |z|^2 overflows: must not select the 1 - z reflection
    @test PolyLog.li2(1e308 + 1.0im) ≈ -251476.34130807768 + 2228.0055990239632im rtol=4*eps(Float64)
    @test PolyLog.li2(1.7e308 - 1e5im) ≈ -251852.80163509981 - 2229.6726168392873im rtol=4*eps(Float64)
    @test PolyLog.li(2, 1e308 + 1.0im) ≈ -251476.34130807768 + 2228.0055990239632im rtol=4*eps(Float64)
    @test PolyLog.li2(ComplexF32(3f38 + 1im)) ≈ ComplexF32(-3921.4106767090691 + 278.33519996701087im) rtol=4*eps(Float32)

    # |z| ~ 1 and Re(z) ~ 1/2: series in u = -log(1 - z) instead of the
    # inversion formula, whose real part suffers from cancellations
    # (previously errors of up to 40 ulps)
    @test real(PolyLog.li2(0.4396899058455329 - 0.9131185716722678im))  ≈  0.19630791348661972 rtol=4*eps(Float64)
    @test imag(PolyLog.li2(0.4396899058455329 - 0.9131185716722678im))  ≈ -1.0261618194716422  rtol=2*eps(Float64)
    @test real(PolyLog.li2(0.500000005 + 1.0im))                        ≈  0.2033537654113755  rtol=4*eps(Float64)
    @test real(PolyLog.li2(0.6833856701850891 - 1.2202728986740112im))  ≈  0.22258946930814721 rtol=4*eps(Float64)
    @test real(PolyLog.li2(1.0 + 1.7320508075688772im))                 ≈  0.10409384998227281 rtol=4*eps(Float64)
    @test imag(PolyLog.li2(1.0 + 1.7320508075688772im))                 ≈  1.9345777171598457  rtol=2*eps(Float64)

    # BigFloat: the series are summed with guard bits (previously errors
    # of up to 27 ulps)
    setprecision(BigFloat, 256) do
        for x in (-0.9964492321014404, -0.9533947873847448, -1.0063529014587402, 0.3)
            @test PolyLog.reli2(big(x)) ≈ setprecision(() -> PolyLog.reli2(big(x)), BigFloat, 400) rtol=2*eps(BigFloat)
        end
        for z in (0.6833856701850891 - 1.2202728986740112im, 0.7285595501349256 - 0.9624552364536484im,
                  0.11753739863321208 - 0.9930684668856108im, 2.0 + 3.0im)
            zb = Complex{BigFloat}(z)
            expected = setprecision(() -> PolyLog.li2(zb), BigFloat, 400)
            @test real(PolyLog.li2(zb)) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(PolyLog.li2(zb)) ≈ imag(expected) rtol=2*eps(BigFloat)
        end
    end
end
