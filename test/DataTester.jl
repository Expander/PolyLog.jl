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
