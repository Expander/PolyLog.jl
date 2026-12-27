"""
    li0(z::Number)

Returns the 0th order polylogarithm ``\\operatorname{Li}_0(z) = z/(1-z)``
of a number ``z`` of type `Number`.


Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li0(0.25)
0.3333333333333333

julia> li0(BigFloat("0.25"))
0.3333333333333333333333333333333333333333333333333333333333333333333333333333348
```
"""
li0(z::Number) = _li0(float(z))

function _li0(z::Number)
    if iszero(z)
        z
    elseif isinf(z)
        oftype(z, -1)
    elseif z isa Complex && iszero(imag(z))
        # keep the sign of imag(z)
        (x, y) = reim(z)
        if isone(x)
            Complex(oftype(x, Inf), y) # pole at z = 1
        else
            Complex(x/(1 - x), y/(1 - x)^2)
        end
    else
        li0_ratio(z)
    end
end

# returns z/(1 - z)
li0_ratio(x::Number) = x/(1 - x)

# returns z/(1 - z), where Im(1/(1 - z)) = Im(z/(1 - z)) is used, because
# it is precise also for large |z|
function li0_ratio(z::Complex)
    w = cinv(1 - z)
    isfinite(w) && return Complex(real(z*w), imag(w))
    # 1/(1 - z) overflows, e.g. for z = 1 + 1e-310i, where Re(z w) = -1:
    # z/(1 - z) = z conj(v)/(|v|^2 2^e) with v = (1 - z)/2^e = a - i ys,
    # where ys = y/2^e
    u = 1 - z
    e = exponent(max(abs(real(u)), abs(imag(u))))
    (x, y) = reim(z)
    a = ldexp(real(u), -e)
    ys = ldexp(y, -e)
    d = a*a + ys*ys
    Complex((ldexp(x*a, -e) - ys*ys)/d, (ldexp(x*ys, -e) + ys*a)/d)
end
