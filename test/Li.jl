struct Ni
    n::Integer
    eps::Float64
end

@testset "li" begin
    nis = (
        Ni(   -100, 2e-13),
        Ni(    -10, 2e-14),
        Ni(     -9, 2e-14),
        Ni(     -8, 2e-14),
        Ni(     -7, 2e-14),
        Ni(     -6, 1e-14),
        Ni(     -5, 1e-14),
        Ni(     -4, 1e-14),
        Ni(     -3, 1e-14),
        Ni(     -2, 1e-14),
        Ni(     -1, 1e-14),
        Ni(      0, 1e-14),
        Ni(      1, 1e-14),
        Ni(      2, 1e-14),
        Ni(      3, 1e-14),
        Ni(      4, 1e-14),
        Ni(      5, 1e-14),
        Ni(      6, 1e-14),
        Ni(    100, 1e-14),
        Ni(1000000, 1e-14)
    )

    for ni in nis
        n = ni.n

        complex_data = read_from(joinpath(@__DIR__, "data", "Li$(n).txt"), BigFloat)
        real_data = filter_real(complex_data)

        # test reli(n, z)
        setprecision(BigFloat, MAX_BINARY_DIGITS) do
            for T in (Float16, Float32, Float64, BigFloat)
                ep = ni.eps*eps(T)/eps(Float64)
                for TN in (Int8, Int16, Int32, Int64, Int128)
                    (n > typemax(TN) || n < typemin(TN)) && continue
                    test_function_on_data(z -> PolyLog.reli(TN(n), z), map(T, real_data), ep, ep)
                end
                test_function_on_data(z -> PolyLog.reli(big(n), z), map(T, real_data), ep, ep)
            end
        end

        # test li(n, z)
        setprecision(BigFloat, MAX_BINARY_DIGITS) do
            for T in (Float32, Float64, BigFloat)
                T == BigFloat && (n < 0 || n > 2) && continue # tests take too long
                # on the unit circle parts of the result that are zero
                # overflow, if z is rounded to Float32
                T == Float32 && n == -100 && continue
                ep = ni.eps*eps(T)/eps(Float64)
                for TN in (Int8, Int16, Int32, Int64, Int128)
                    (n > typemax(TN) || n < typemin(TN)) && continue
                    test_function_on_data(z -> PolyLog.li(TN(n), z), map(Complex{T}, complex_data), ep, ep)
                end
                test_function_on_data(z -> PolyLog.li(big(n), z), map(Complex{T}, complex_data), ep, ep)
            end
        end

        test_signed_zeros(z -> PolyLog.li(n, z), x -> PolyLog.reli(n, x), types=(Float16, Float32, Float64))

        # Li(n,1) = zeta(n) for n > 0 and Li(n,1) has a pole for n <= 0
        zeta = n > 0 ? PolyLog.zeta(n, Float64) : Inf

        test_value_for_types(x -> PolyLog.reli(n, x), 1, zeta)
        test_value_for_types(x -> PolyLog.li(n, x), 1, zeta)
        test_value_for_types(z -> PolyLog.li(n, z), 1, zeta, complex=true)
        @test PolyLog.reli(n, BigFloat("1.0")) == (n > 0 ? PolyLog.zeta(n, BigFloat) : Inf)
        @test PolyLog.li(n, BigFloat("1.0")) == (n > 0 ? PolyLog.zeta(n, BigFloat) : Inf)
        @test PolyLog.li(n, BigFloat("1.0") + 0im) == (n > 0 ? PolyLog.zeta(n, BigFloat) : Inf)
    end

    # value sensitive to proper treatment of 0.0 vs -0.0 in imag(z)
    z = 1.5 + 0.0im
    @test PolyLog.li(10,  z) ≈ 1.5022603281703005298 - 2.56429642116111388671e-9im atol=1e-14 rtol=1e-14
    @test PolyLog.li(10, -z) ≈ -1.4978556954869267594 atol=1e-14

    @test isnan(PolyLog.reli(10, NaN))
    @test isnan(PolyLog.reli(10, BigFloat(NaN)))
    @test isinf(PolyLog.reli(10, Inf))
    @test isinf(PolyLog.reli(10, BigFloat(Inf)))
    @test isnan(PolyLog.li(10, NaN))
    @test isnan(PolyLog.li(10, BigFloat(NaN)))
    @test isinf(PolyLog.li(10, Inf))
    @test isinf(PolyLog.li(10, BigFloat(Inf)))

    # limits x -> ±Inf: Li(n,x) is a rational function for n <= 0
    for x in (Inf, -Inf)
        for T in (Float16, Float32, Float64, BigFloat)
            @test PolyLog.reli(0, T(x)) == -1
            @test PolyLog.li(0, Complex{T}(x)) == -1
            for n in (-10, -2, -1)
                @test PolyLog.reli(n, T(x)) == 0
                @test PolyLog.li(n, Complex{T}(x)) == 0
            end
            for n in (1, 2, 7)
                @test PolyLog.reli(n, T(x)) == -Inf
            end
        end
        @test PolyLog.li(0, Complex(1.0, x)) == -1
        @test PolyLog.li(-3, Complex(1.0, x)) == 0
    end

    # pole at z = 1 for n <= 0
    for n in (-10, -1, 0)
        @test PolyLog.reli(n, 1.0) == Inf
        @test PolyLog.li(n, 1.0 + 0.0im) == Inf
        @test PolyLog.reli(n, 1) == Inf
    end
    @test PolyLog.reli(0, 1.0) == PolyLog.li0(1.0)
    @test PolyLog.li(0, 1.0 + 0.0im) == PolyLog.li0(1.0 + 0.0im)

    # infinite and NaN arguments
    for (n, f, ref) in ((1, PolyLog.li1, PolyLog.reli1), (2, PolyLog.li2, PolyLog.reli2),
                        (3, PolyLog.li3, PolyLog.reli3), (4, PolyLog.li4, PolyLog.reli4),
                        (5, PolyLog.li5, nothing), (6, PolyLog.li6, nothing),
                        (7, z -> PolyLog.li(7, z), x -> PolyLog.reli(7, x)))
        for T in (Float16, Float32, Float64, BigFloat), x in (T(Inf), T(-Inf))
            ref === nothing || @test ref(x) == -Inf
            for z in (Complex(x, zero(T)), Complex(one(T), x), Complex(x, x), Complex(x, -x))
                @test f(z) == Complex(T(-Inf), zero(T))
            end
        end
        @test isnan(f(Complex(NaN, 1.0)))
    end

    # large n and large |z|: l^n and 1/n! overflow/underflow separately
    @test PolyLog.li(179, 1e43 + 0im) ≈ 1.0000000000008758e43 - 8.5917506741602987e30im rtol=1e-14
    @test PolyLog.li(179, 1e43 + 1e30im) ≈ 1.0000000000008758e43 + 9.5917506741617961e30im rtol=1e-14
    @test PolyLog.li(179, -1e43 + 0im) ≈ -9.9999999999885495e42 rtol=1e-14
    @test PolyLog.reli(179, -1e43) ≈ -9.9999999999885495e42 rtol=1e-14
    @test PolyLog.reli(179, 1e43) ≈ 1.0000000000008758e43 rtol=1e-14

    # real z outside of the branch cut: the sign of a zero imaginary part
    # is kept
    for (n, f) in ((0, PolyLog.li0), (1, PolyLog.li1), (2, PolyLog.li2),
                   (3, PolyLog.li3), (4, PolyLog.li4), (5, PolyLog.li5),
                   (6, PolyLog.li6))
        for T in (Float16, Float32, Float64, BigFloat)
            for x in (T(-3), T(-1), T(-0.5), -T(0), T(0), T(0.5), T(1)), y in (T(0), -T(0))
                z = Complex(x, y)
                for res in (f(z), PolyLog.li(n, z))
                    @test iszero(imag(res))
                    @test signbit(imag(res)) == signbit(y)
                    @test real(res) ≈ PolyLog.reli(n, x) rtol=4*eps(T)
                end
                @test !signbit(imag(f(x)))
            end
            # for n = 0 there is no branch cut
            if n == 0
                @test !signbit(imag(f(Complex(T(2),  T(0)))))
                @test  signbit(imag(f(Complex(T(2), -T(0)))))
            end
        end
    end

    # branch cut for n > 0 and real z > 1: the value below the cut is
    # returned, independent of the sign of the zero imaginary part
    for (n, f) in ((1, PolyLog.li1), (2, PolyLog.li2), (3, PolyLog.li3),
                   (4, PolyLog.li4), (5, PolyLog.li5), (6, PolyLog.li6),
                   (1, z -> PolyLog.li(1, z)), (2, z -> PolyLog.li(2, z)),
                   (5, z -> PolyLog.li(5, z)), (10, z -> PolyLog.li(10, z)))
        for T in (Float16, Float32, Float64, BigFloat), x in (T(2), T(10))
            below = f(Complex(x, T == BigFloat ? -T(1e-300) : -floatmin(T)))
            im_below = -big(pi)*log(big(x))^(n - 1)/factorial(n - 1)
            for z in (Complex(x, zero(T)), Complex(x, -zero(T)), x)
                @test f(z) ≈ below rtol=16*eps(T)
                @test imag(f(z)) ≈ im_below rtol=16*eps(T) atol=floatmin(T)
            end
        end
    end

    # test close to x = -1 and x = 1, where the Taylor series converges
    # slowly, with a working precision that may differ from the one of x
    for n in (3, 5, 10, 20, 30, 60), x in (-1 + big(1e-12), -1 - big(1e-12), 1 - big(1e-12), big(-0.95), big(0.95))
        expected = setprecision(() -> real(PolyLog.li(n, Complex(x, big(1e-200)))), BigFloat, 400)
        for prec in (128, 256)
            @test setprecision(() -> PolyLog.reli(n, x), BigFloat, prec) ≈ expected rtol=16*big(2.0)^(1 - prec)
        end
    end

    # Points close to the branch cut, the negative real axis, z = 1 and the
    # borders of the different approximations, where the real and imaginary
    # parts must be precise separately.  The points are exactly
    # representable, except for small imaginary parts.  Points close to a
    # zero of the real or imaginary part are not included.  The borders of
    # the approximations are enclosed by neighbouring points.
    setprecision(BigFloat, MAX_BINARY_DIGITS) do
        critical_data = read_with_order_from(joinpath(@__DIR__, "data", "LiCritical.txt"), BigFloat)
        tol(n) = n < -30 ? 512 : (n < 0 ? 256 : (n <= 10 ? 16 : 128))
        test_critical_data(critical_data, Float16 , n -> 2*eps(Float16)) # calculated with Float64
        test_critical_data(critical_data, Float32 , n -> 2*eps(Float32)) # calculated with Float64
        test_critical_data(critical_data, Float64 , n -> tol(n)*eps(Float64))
        test_critical_data(critical_data, BigFloat, n -> tol(n)*eps(BigFloat))
    end

    # tiny imaginary part close to the negative real axis and close to the
    # branch cut: Im(Li(n,x+iy)) = y Li(n-1,x)/x +- pi log(x)^(n-1)/(n-1)!
    for n in (-10, -7, -3, 3, 5, 7, 20), x in (-0.6, -1.0, -5.0), y in (1e-200, -1e-200)
        @test imag(PolyLog.li(n, Complex(x, y))) ≈ y*PolyLog.reli(n - 1, x)/x rtol=64*eps(Float64)
    end
    for n in (2, 3, 4, 5, 6, 7, 20), x in (1.25, 3.0, 20.0), s in (-1, 1)
        @test imag(PolyLog.li(n, Complex(x, s*1e-200))) ≈ s*pi*log(x)^(n - 1)/factorial(n - 1) rtol=64*eps(Float64)
    end

    # Im(z) = ±nextfloat(0.0), where Im(log(z)) underflows to a signed
    # zero, which determines the side of the branch cut
    for (n, f) in ((3, PolyLog.li3), (4, PolyLog.li4), (5, PolyLog.li5), (6, PolyLog.li6),
                   (3, z -> PolyLog.li(3, z)), (7, z -> PolyLog.li(7, z))),
        x in (2.0, 2.5), s in (-1, 1)
        @test imag(f(Complex(x, s*nextfloat(0.0)))) ≈ s*pi*log(x)^(n - 1)/factorial(n - 1) rtol=64*eps(Float64)
    end

    # -n must not overflow for small integer types
    @test PolyLog.reli(Int8(-128), -0.5) ≈ 6.8441712706018885e149 rtol=156*8*eps(Float64)
    @test PolyLog.reli(Int8(-128), 0.5) == PolyLog.reli(-128, 0.5)
    @test PolyLog.li(Int8(-128), -0.5 + 0.1im) == PolyLog.li(-128, -0.5 + 0.1im)

    # unsigned n must not wrap around in n - j
    for TN in (UInt8, UInt16, UInt32, UInt64, UInt128)
        for n in (0, 1, 2, 5, 7)
            @test PolyLog.reli(TN(n), 0.9) == PolyLog.reli(n, 0.9)
            @test PolyLog.li(TN(n), 0.9 + 0.1im) == PolyLog.li(n, 0.9 + 0.1im)
        end
    end
    @test PolyLog.reli(UInt(5), 0.9) ≈ 0.92926719644600579 rtol=4*eps(Float64)
    @test PolyLog.li(UInt(7), 0.9 + 0.1im) ≈ 0.90661689546433118 + 0.10154052131822019im rtol=4*eps(Float64)
    @test PolyLog.reli(true, 0.5) == PolyLog.reli(1, 0.5)

    # Int128 and BigInt orders give the same results as Int orders, and
    # huge orders do not promote the result to BigFloat
    for TN in (Int128, BigInt), n in (-10, -7, -3, 0, 2, 6, 1000), x in (-3.0, 0.5, 2.0)
        @test PolyLog.reli(TN(n), x) === PolyLog.reli(n, x)
        @test PolyLog.li(TN(n), Complex(x, 0.5)) === PolyLog.li(n, Complex(x, 0.5))
    end
    for n in (big(2)^63, UInt64(2)^63, typemax(UInt128)), x in (-3.0, -1.0, 0.5, 2.0)
        @test PolyLog.reli(n, x) isa Float64
        @test PolyLog.reli(n, x) ≈ x rtol=eps(Float64)
        @test PolyLog.li(n, Complex(x, 0.5)) isa ComplexF64
    end
    @test PolyLog.reli(big(2)^63, big(-3.0)) ≈ -3 rtol=eps(BigFloat)

    # large negative orders are widened, such that -n, 1 - n etc. do not
    # overflow (previously DomainError for n = typemin(Int))
    @test PolyLog.signed_n(typemin(Int)) === Int128(typemin(Int))
    @test PolyLog.signed_n(typemin(Int)÷4) === typemin(Int)÷4
    @test PolyLog.signed_n(Int128(typemin(Int))) === Int128(typemin(Int))
    @test PolyLog.signed_n(-Int128(2)^100) isa BigInt
    @test PolyLog.signed_n(-Int128(2)^100) == -big(2)^100
    @test PolyLog.reli(Int128(typemin(Int)), 0.5) === PolyLog.reli(typemin(Int), 0.5)

    # z ~ ±i r with 3/4 < r < 7/5: Re(Li(n,z)) ~ -r^2/2^n is small, so
    # the absolute error of order eps |Li(n,z)| of the series around z = 1
    # is too large (previously errors of up to 1e183 ulps for Float64).
    # The Taylor series (asymptotic for r > 1) or guard bits are used.
    for n in (20, 50, 100, 1000), r in (0.8, 1.0, 1.2, 1.39), x in (0.0, 1e-5), s in (1, -1)
        z = Complex(x, s*r)
        expected = setprecision(() -> PolyLog.li(n, Complex{BigFloat}(z)), BigFloat, 600)
        @test real(PolyLog.li(n, z)) ≈ real(expected) rtol=2*eps(Float64)
        @test imag(PolyLog.li(n, z)) ≈ imag(expected) rtol=2*eps(Float64)
    end
    setprecision(BigFloat, 256) do
        for n in (7, 20, 50, 100, 300), r in (0.8, 1.0, 1.2, 1.39), x in (0.0, 1e-5, 0.01)
            z = Complex(big(x), big(r))
            expected = setprecision(() -> PolyLog.li(n, z), BigFloat, 712)
            @test real(PolyLog.li(n, z)) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(PolyLog.li(n, z)) ≈ imag(expected) rtol=2*eps(BigFloat)
        end
    end
    # the same for |z| >= 7/5, where the inversion formula is imprecise
    for n in (100, 300, 10^6), z in (2im, -10im, 1e3im, 1e3*cis(0.49*pi), -0.01 + 1e3im)
        # for n = 10^6, Re(Li(n,z)) underflows
        expected = ComplexF64(setprecision(() -> PolyLog.li(n, Complex{BigFloat}(z)), BigFloat, 600))
        @test real(PolyLog.li(n, z)) ≈ real(expected) rtol=4*eps(Float64)
        @test imag(PolyLog.li(n, z)) ≈ imag(expected) rtol=4*eps(Float64)
    end
    # Float64, large |z|: the rounding error of log(z) is amplified by a
    # factor of up to n in the inversion formula, which is corrected to
    # first order (previously errors of up to 480 ulps)
    for n in (20, 100, 1000), z in (3e10 + 4e10im, -1e20 + 2e19im, 1e100*cis(0.3*pi), -1e100*cis(0.1*pi), 5.5e295 + 7.3e295im, -6.5e269 - 4.5e269im, 1.4e115 - 2.3e115im)
        expected = ComplexF64(setprecision(() -> PolyLog.li(n, Complex{BigFloat}(z)), BigFloat, 600))
        @test real(PolyLog.li(n, z)) ≈ real(expected) rtol=10*eps(Float64)
        @test imag(PolyLog.li(n, z)) ≈ imag(expected) rtol=10*eps(Float64)
    end
    for n in (10, 11, 100, 1000), x in (1e10, -1e10, 1e100, -1e100, 1e300, -1e300)
        expected = Float64(setprecision(() -> PolyLog.reli(n, BigFloat(x)), BigFloat, 600))
        @test PolyLog.reli(n, x) ≈ expected rtol=10*eps(Float64)
    end
    for r in (3e3, 1e10, 2.0^1000, 1.7e308, 1e-300, 5e-324, 2.5)
        (hi, lo) = PolyLog.log_hi_lo(r)
        @test hi == log(r) || abs(hi - log(r)) <= eps(log(r))
        @test abs(BigFloat(hi) + BigFloat(lo) - setprecision(() -> log(BigFloat(r)), BigFloat, 300)) <= eps(Float64)/2
    end
    @test PolyLog.log_dl(1e3) == (log(1e3), 0.0)
    @test PolyLog.log_dl(Inf) == (Inf, 0.0)
    @test PolyLog.log_dl(Complex(1e3, 1.0), false) == (log(Complex(1e3, 1.0)), 0.0)
    @test PolyLog.log_dl(Complex(-1e5, -0.0), true)[1] == Complex(PolyLog.log_hi_lo(1e5)[1], pi)
    @test PolyLog.log_dl(Complex(-1e5, -0.0), false)[1] == Complex(PolyLog.log_hi_lo(1e5)[1], -pi)
    @test PolyLog.log_dl(Complex(1e5, -0.0), true)[1] === Complex(PolyLog.log_hi_lo(1e5)[1], 0.0)
    @test PolyLog.log_dl(Complex(Inf, 1.0), true) == (Complex(Inf, 0.0), 0.0)
    @test PolyLog.log_dl(Complex{BigFloat}(1e5, 1.0), true)[2] == 0
    for l in (23.1, 23.1 + 0.7im, 1e3 - 3.1im)
        (s, e) = PolyLog.square_err(l)
        @test s == l*l
        @test iszero(Complex{BigFloat}(s) - Complex{BigFloat}(l)^2) || abs(Complex{BigFloat}(s)/Complex{BigFloat}(l)^2 - 1 - e) <= 4*eps(Float64)^2
    end
    @test PolyLog.unity_re_guard(10, big(0.5)) == 0
    @test PolyLog.unity_re_guard(10, Complex(0.5, 0.4)) == 0
    @test PolyLog.unity_re_guard(10, Complex(0.0, 0.4)) == 10
    @test PolyLog.unity_re_guard(10, Complex(0.1, 0.4)) == 2

    # BigFloat, large |z|: the inversion formula is calculated with guard
    # bits, because the rounding error of log(z) is amplified (previously
    # errors of up to 250 eps)
    setprecision(BigFloat, 256) do
        for n in (7, 20, 100, 1000), z in (3e25 - 4e25im, -1e30 + 1e20im, 2e50 + 1e-10im, 1e300 + 1e300im)
            zb = Complex{BigFloat}(z)
            expected = setprecision(() -> PolyLog.li(n, zb), BigFloat, 400)
            @test PolyLog.li(n, zb) ≈ expected rtol=2*eps(BigFloat)
        end
        # |z| ~ 1: the Taylor series, the series around z = 1 and the
        # duplication formula are calculated with guard bits (previously
        # errors of up to 22 ulps)
        for n in (3, 5, 8, 20), z in (-0.74609375 + 0.07489013671875im, 0.6316489008442172 - 0.10240790198622396im,
                                      -0.44999998807907104 + 0.7794228792190552im, -0.505859375 - 0.90576171875im,
                                      -0.9932780861854553 + 0.34010881185531616im, -0.9950041652780257 + 0.09983341664682836im,
                                      1.392578125 - 0.309814453125im, -1.212890625 - 0.7001953125im)
            zb = Complex{BigFloat}(z)
            expected = setprecision(() -> PolyLog.li(n, zb), BigFloat, 400)
            res = PolyLog.li(n, zb)
            @test real(res) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(res) ≈ imag(expected) rtol=2*eps(BigFloat)
        end
        for n in (7, 20, 100, 1000), x in (1e30, -1e30, 1e300, -1e300)
            expected = setprecision(() -> PolyLog.reli(n, big(x)), BigFloat, 400)
            @test PolyLog.reli(n, big(x)) ≈ expected rtol=2*eps(BigFloat)
            expected = setprecision(() -> imag(PolyLog.li(n, big(x))), BigFloat, 400)
            @test imag(PolyLog.li(n, big(x))) ≈ expected rtol=2*eps(BigFloat)
        end

        # |log(z)| >> 1: the r.h.s. of the inversion formula is summed
        # from its largest terms in O(sqrt(|log(z)|)) instead of
        # O(min(n,|log(z)|)) operations (previously more than 60 s for
        # n = 2^40).  For |log(z)| = 1700 the reference at 400 bits is
        # calculated with the previous summation.
        for n in (10, 1699, 1700, 1701, 1702, 1750, 3001, 5001), t in (1, -3)
            z = exp(Complex(big(1700), big(t)))
            expected = setprecision(() -> PolyLog.li(n, z), BigFloat, 400)
            @test real(PolyLog.li(n, z)) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(PolyLog.li(n, z)) ≈ imag(expected) rtol=2*eps(BigFloat)
            x = sign(t)*exp(big(1700))
            @test PolyLog.reli(n, x) ≈ setprecision(() -> PolyLog.reli(n, x), BigFloat, 400) rtol=2*eps(BigFloat)
        end
        # Li(n,z) -> z for n -> Inf.  On Windows, where Clong has 32 bits,
        # the BigFloat exponent range is limited to ±(2^30 - 1), such that
        # exp(2^38) overflows.
        for e in (29, 38)
            x = exp(big(2)^e)
            isfinite(x) || continue
            z = exp(Complex(big(2)^e, big(1)))
            @test PolyLog.li(2^40, z) ≈ z rtol=eps(BigFloat)
            @test PolyLog.reli(2^40,  x) ≈  x rtol=eps(BigFloat)
            @test PolyLog.reli(2^40, -x) ≈ -x rtol=eps(BigFloat)
        end
        # n ~ |log(z)| >> p^2: uniform asymptotic expansion of the
        # incomplete gamma function in O(p^2) instead of O(sqrt(|log(z)| p))
        # operations (previously 22 s for n = 2^40).  For n = 500002 the
        # reference at 400 bits is calculated with the summation.
        for (n, d) in ((500002, 0.0), (500003, 700.5), (500002, -1500.25), (500002, 25000.0)), t in (1, -3)
            L = n - 2 + big(d)
            z = exp(Complex(L, big(t)))
            expected = setprecision(() -> PolyLog.li(n, z), BigFloat, 400)
            @test real(PolyLog.li(n, z)) ≈ real(expected) rtol=2*eps(BigFloat)
            @test imag(PolyLog.li(n, z)) ≈ imag(expected) rtol=2*eps(BigFloat)
            x = sign(t)*exp(L)
            @test PolyLog.reli(n, x) ≈ setprecision(() -> PolyLog.reli(n, x), BigFloat, 400) rtol=2*eps(BigFloat)
        end
        z = exp(Complex(big(2)^40 + big"12345.5", big(-2)))
        @test PolyLog.li(2^40 + 3, z) ≈ setprecision(() -> PolyLog.li(2^40 + 3, z), BigFloat, 320) rtol=2*eps(BigFloat)
    end
end
