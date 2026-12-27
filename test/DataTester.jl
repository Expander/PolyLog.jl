# return entries from complex n x 2 matrix for which first element is real
function filter_real(data)
    z1 = [real(data[i,1]) for i in 1:size(data, 1) if imag(data[i,1]) == 0.0]
    z2 = [real(data[i,2]) for i in 1:size(data, 1) if imag(data[i,1]) == 0.0]
    hcat(z1, z2)
end

# return entries from complex n x 2 matrix for which |Im(z)| larger than smallest value
function filter_ComplexF16(data)
    z1 = [data[i,1] for i in 1:size(data, 1) if abs(imag(data[i,1])) > 0.5e-7]
    z2 = [data[i,2] for i in 1:size(data, 1) if abs(imag(data[i,1])) > 0.5e-7]
    hcat(z1, z2)
end

# apply function row-wise to first element and compare with second element
function test_function_on_data(fn, data, atol, rtol)
    for i in 1:size(data, 1)
        x = fn(data[i,1])
        y = data[i,2]
        if typeof(x) <: Complex
            if isinf(real(x)) && isinf(real(y))
                @test imag(x) ≈ imag(y) atol=atol rtol=rtol
            elseif isinf(imag(x)) && isinf(imag(y))
                @test real(x) ≈ real(y) atol=atol rtol=rtol
            else
                @test x ≈ y atol=atol rtol=rtol
            end
        else
            @test x ≈ y atol=atol rtol=rtol
        end
    end
end

# returns true if x can be converted to type T without overflow or loss
# of precision due to underflow
is_normal_in(x, ::Type{T}) where T = iszero(x) || floatmin(T) < abs(x) < floatmax(T)
is_normal_in(z::Complex, ::Type{T}) where T = is_normal_in(real(z), T) && is_normal_in(imag(z), T)

# compare reli(n, z) and li(n, z) with the data (n, z, Li(n,z)), where
# the real and imaginary parts are compared separately with the relative
# tolerance rtol(n)
function test_critical_data(data, ::Type{T}, rtol) where T
    for (n, z, expected) in data
        (is_normal_in(z, T) && is_normal_in(expected, T)) || continue
        x, y = T(real(z)), T(imag(z))
        tol = rtol(n)

        # on the real axis the result must not depend on the sign of
        # zero, except for the sign of a vanishing imaginary part
        for res in (iszero(y) ? (PolyLog.li(n, Complex(x, y)), PolyLog.li(n, Complex(x, -y))) : (PolyLog.li(n, Complex(x, y)),))
            @test real(res) ≈ real(expected) rtol=tol
            @test imag(res) ≈ imag(expected) rtol=tol
        end

        if iszero(y)
            @test PolyLog.reli(n, x) ≈ real(expected) rtol=tol
        end
    end
end

# test the signs of zero results for the arguments 0.0 and -0.0, where
# li returns a complex number and reli (if given) a real number
function test_signed_zeros(li, reli = nothing; types = (Float16, Float32, Float64, BigFloat))
    for T in types, x in (zero(T), -zero(T))
        if reli !== nothing
            @test signbit(reli(x)) == signbit(x)
        end
        # real argument: the imaginary part is +0.0
        @test signbit(real(li(x))) == signbit(x)
        @test !signbit(imag(li(x)))
        # complex argument: the signs are kept
        for y in (zero(T), -zero(T))
            res = li(Complex(x, y))
            @test signbit(real(res)) == signbit(x)
            @test signbit(imag(res)) == signbit(y)
        end
    end
end

# test f(x) ≈ expected for x of type Float64 (with tolerance rtol),
# Float32 and Float16, and that the results for Rational and Int
# arguments are equal to the one for Float64.  If complex = true, f is
# called with complex arguments with zero imaginary part.
function test_value_for_types(f, x, expected; rtol = 0, complex = false)
    c(a) = complex ? Complex(a, zero(a)) : a
    @test f(c(Float64(x))) ≈ expected rtol=rtol
    @test f(c(Float32(x))) ≈ expected
    @test f(c(Float16(x))) ≈ expected
    @test f(c(Rational{Int}(x))) == f(c(Float64(x)))
    @test f(c(Int(x))) == f(c(Float64(x)))
end

# compare f(z) with the reference f(z) calculated with ref_prec bits, the
# real and imaginary parts separately.  For z of a type other than
# BigFloat, the reference is calculated from big(z) and rounded to the
# type of f(z).
function test_vs_reference(f, z, ref_prec; rtol = 2*eps(real(float(typeof(z)))))
    res = f(z)
    expected = setprecision(() -> f(real(typeof(z)) == BigFloat ? z : big(z)), BigFloat, ref_prec)
    expected = oftype(res, expected)
    @test real(res) ≈ real(expected) rtol=rtol
    res isa Complex && @test imag(res) ≈ imag(expected) rtol=rtol
end
