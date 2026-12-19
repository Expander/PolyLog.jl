"""
    reli1(x::Real)

Returns the real part of the 1st order polylogarithm
``\\Re[\\operatorname{Li}_1(x)] = -\\Re[\\ln(1 - z)]`` of a real number
``x`` of type `Real`.

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> reli1(0.5)
0.6931471805599453

julia> reli1(BigFloat("0.5"))
0.6931471805599453094172321214581765680755001343602552541206800094933936219696955
```
"""
reli1(x::Real) = _reli1(float(x))

function _reli1(x::Real)
    if x == zero(x)
        x
    elseif x < one(x)
        -log(one(x) - x)
    elseif x == one(x)
        oftype(x, Inf)
    else # x > 1
        -log(x - one(x))
    end
end

"""
    li1(z::Complex)

Returns the complex 1st order polylogarithm
``\\operatorname{Li}_1(z) = -\\ln(1 - z)`` of a complex number
``z`` of type `Complex`.

The function has a branch cut along the real axis for ``z > 1``.  On
the cut, i.e. if the imaginary part of ``z`` is zero, the value below
the cut,
``\\lim_{\\varepsilon\\to 0^+}\\operatorname{Li}_1(z - i\\varepsilon)``,
is returned, independent of the sign of the zero.

If only real arguments ``z\\in\\mathbb{R}`` are considered and one is
interested only in the real part, ``\\Re[\\operatorname{Li}_1(z)]``,
refer to the function [`reli1`](@ref), which may be a faster
alternative.

See also [`reli1`](@ref).

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li1(1.0 + 1.0im)
-0.0 + 1.5707963267948966im

julia> li1(BigFloat("1.0") + 1im)
-0.0 + 1.570796326794896619231321691639751442098584699687552910487472296153908203143099im
```
"""
li1(z::Complex) = _li1(float(z))

function _li1(z::Complex)
    if iszero(imag(z)) && real(z) <= one(real(z))
        # keep the sign of imag(z)
        x = real(z)
        Complex(iszero(x) ? x : -log1p(-x), imag(z))
    else
        -clog1p(-z)
    end
end

li1(z::Real) = li1(Complex(z))
