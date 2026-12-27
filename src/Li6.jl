"""
    li6(z::Complex)

Returns the complex 6th order polylogarithm
``\\operatorname{Li}_6(z)`` of a complex number ``z`` of type
`Complex`.

For ``z`` of a complex type other than `ComplexF16`, `ComplexF32` or
`ComplexF64`, e.g. `Complex{BigFloat}`, the general function
[`li`](@ref) is called as `li(6, z)`.

The function has a branch cut along the real axis for ``z > 1``.  On
the cut, i.e. if the imaginary part of ``z`` is zero, the value below
the cut,
``\\lim_{\\varepsilon\\to 0^+}\\operatorname{Li}_6(z - i\\varepsilon)``,
is returned, independent of the sign of the zero.

Author: Alexander Voigt

License: MIT

# Example
```jldoctest; setup = :(using PolyLog)
julia> li6(1.0 + 1.0im)
0.996149796835317 + 1.0335544477237482im
```
"""
li6(z::Complex) = _li6(float(z))

li6(z::Real) = li6(Complex(z))

_li6(z::ComplexF16) = oftype(z, _li6(ComplexF32(z)))

_li6(z::ComplexF32) = oftype(z, _li6(ComplexF64(z)))

# other floating point types, e.g. BigFloat
_li6(z::Complex) = li(6, z)

function _li6(z::ComplexF64)::ComplexF64
    isnan(z) && return oftype(z, NaN)
    isinf(z) && return oftype(z, -Inf)

    if iszero(imag(z)) && real(z) <= 1.0
        x = real(z)
        re = if iszero(x)
            x
        elseif x == 1.0
            ZETA6_F64
        elseif x == -1.0
            -31/32*ZETA6_F64
        else
            real(li6_approx(z))
        end
        return Complex(re, imag(z)) # keep the sign of imag(z)
    end

    if iszero(imag(z))
        # z is on the branch cut: return the value below the cut
        li6_approx(Complex(real(z), -0.0))
    else
        li6_approx(z)
    end
end

# returns Li6(z) for finite z not equal to 0 or 1
function li6_approx(z::ComplexF64)::ComplexF64
    u = log(z)

    if abs2(u) < 1.0
        C = (
            -1.6534391534391534e-05, 2.2964432686654909e-08,
            -9.9413128513657614e-11, 6.6912682653423394e-13,
            -5.7933058574392549e-15
        )

        u2 = u*u
        u4 = u2*u2
        c1 = ZETA5_F64
        c2 = 0.54116161685556910
        c3 = 0.20034281719326571
        c4 = 0.068538919452009435
        # log (not clog), because Im(u) may be a signed zero when
        # Im(log(z)) underflows; its sign is the side of the branch cut
        c5 = 1/120*(137/60 - log(-u))
        c6 = -1/1440

        ZETA6_F64 + u2*c2 + u4*(c4 + u2*c6) +
        u*(c1 + u2*c3 + u4*(c5 + u2*C[1]) +
           u4*u4*(C[2] + u2*C[3] + u4*(C[4] + u2*C[5])))
    else
        B = (
            1.0                   , -31.0/64.0             ,
            1.5241340877914952e-01, -3.4365555877057613e-02,
            5.7174797239368999e-03, -6.8180453746570645e-04,
            4.9960361948734493e-05, -4.9166051196039048e-07,
           -3.0632975161302164e-07,  1.4414599270849095e-08,
            3.7272438230924107e-09, -3.7300867345487607e-10,
           -5.1246526816085832e-11,  9.0541930956636683e-12,
            6.7381882615512517e-13, -2.1215831150303135e-13,
           -6.8408811719011698e-15,  4.8691178462005581e-15,
           -4.8439878499872510e-18, -1.1027104849107491e-16
        )

        (u, rest, sgn) = if real(u) <= 0.0 # |z| <= 1
            (_li1(z), 0.0 + 0.0im, 1.0)
        elseif real(z) > 0.0 # |z| > 1
            # inversion formula in terms of u = log(z), where only the
            # last term is discontinuous on the branch cut
            u2 = u*u
            jump = copysign(pi/120, imag(z))*u*u2*u2
            (_li1(inv(z)), 2*ZETA6_F64 + u2*(ZETA4_F64 + u2*(1/12*ZETA2_F64 - 1/720*u2)) + jump*im, -1.0)
        else # |z| > 1
            # angle(-z) is precise for z close to the negative real axis
            lmz = Complex(real(u), angle(-z)) # log(-z)
            lmz2 = lmz*lmz
            (_li1(inv(z)), -31/16*ZETA6_F64 + lmz2*(-7/8*ZETA4_F64 + lmz2*(-1/24*ZETA2_F64 - 1/720*lmz2)), -1.0)
        end

        u2 = u*u
        u4 = u2*u2
        u8 = u4*u4

        rest + sgn*(
            u*B[1] +
            u2*(B[2] + u*B[3]) +
            u4*(B[4] + u*B[5] + u2*(B[6] + u*B[7])) +
            u8*(B[8] + u*B[9] + u2*(B[10] + u*B[11]) +
            u4*(B[12] + u*B[13] + u2*(B[14] + u*B[15]))) +
            u8*u8*(B[16] + u*B[17] + u2*(B[18] + u*B[19] + u2*B[20]))
        )
    end
end
