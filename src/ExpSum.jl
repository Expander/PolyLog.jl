# Parity-restricted partial sums of the exponential series
#
# P(N,l) = sum(j=N,N-2,...,≥0, l^j/j!)
#
# for N ~ Re(l) >> 1, calculated in O(p^2) operations, where p is the
# precision, instead of O(sqrt(N p)) operations for the summation of the
# significant terms.  Used for the inversion formula of Li(n,z) with
# n ~ |log(z)|.

# returns true if P(N,l) shall be calculated with parity_exp_sum
function use_parity_exp_sum(N::Integer, l::ComplexOrReal{T}) where T
    p = precision(T)
    N >= 4*p^2 && 16*abs(real(l) - N) <= N
end

# returns erfc(x)
function mpfr_erfc(x::BigFloat)
    r = BigFloat()
    ccall((:mpfr_erfc, libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Int32), r, x, ROUNDING_MODE[])
    r
end

# returns v - log(1 + v) for |v| < 1/2 without cancellations
function v_minus_log1p(v::T) where T
    sum = zero(T)
    vk = v*v
    for k in 2:typemax(Int)
        old_sum = sum
        sum += (isodd(k) ? -vk : vk)/k
        sum == old_sum && break
        vk *= v
    end
    sum
end

# returns the coefficients a[k] (k = 1:M) of the power series
# v(eta) = sum(k, a[k] eta^k), defined by eta^2/2 = v - log(1 + v),
# from the differential equation v v' = eta (1 + v)
function temme_v_coeffs(M::Integer, ::Type{T}) where T
    a = zeros(T, M)
    a[1] = one(T)
    for n in 2:M
        s = a[n - 1]
        for i in 2:(n - 1)
            s -= a[i]*(n + 1 - i)*a[n + 1 - i]
        end
        a[n] = s/(n + 1)
    end
    a
end

# returns sum(j=0:N, X^j/j!) = exp(X) Q(N+1,X) for N ~ X >> 1, given
# aN = X^N/N!, from the uniform asymptotic expansion of the incomplete
# gamma function (N.M. Temme, SIAM J. Math. Anal. 10 (1979) 757):
#
# sum(j=0:N, X^j/j!) = exp(X)/2 erfc(eta0 sqrt(N/2))
#                      + X^N/N! sum(k=0:Inf, q[k](eta0)/N^k)
#
# where eta0^2/2 = v0 - log(1 + v0), v0 = X/N - 1, sign(eta0) = sign(v0),
# and with h[0](eta) = dv/deta:
#
# q[k](eta) = (h[k](eta) - h[k](0))/eta,  h[k+1](eta) = q[k]'(eta)
#
# The power series of v(eta) converges for |eta| < sqrt(4 pi).
function trunc_exp_uniform(N::Integer, X::T, aN::T) where T
    p = precision(T)
    v0 = (X - N)/N
    eta0 = sign(v0)*sqrt(2*v_minus_log1p(v0))
    E = exp(X)*mpfr_erfc(eta0*sqrt(T(N)/2))/2

    # number of terms K of the asymptotic series, whose terms decrease
    # by a factor of about 4 pi N/(2k)^2
    (K, bits) = (0, 0.0)
    while bits < p + 10
        K += 1
        bits += log2(4*pi*Float64(N)/(2*K)^2)
    end
    # number of terms needed to evaluate q[k](eta0)
    M = 2*K + ceil(Int, (p + 10)/log2(3.5/max(Float64(abs(eta0)), 2.0^(-p)))) + 10

    a = temme_v_coeffs(M + 1, T)
    h = [m*a[m] for m in 1:(M + 1)] # h[i] = coefficient of eta^(i-1) in h[k]
    sum = zero(T)
    Nk = one(T)
    for k in 0:K
        # q[k](eta0) = sum(m>=1, h[m+1] eta0^(m-1))
        q = zero(T)
        for i in length(h):-1:2
            q = q*eta0 + h[i]
        end
        old_sum = sum
        sum += q/Nk
        sum == old_sum && break
        h = temme_next_coeffs(h)
        Nk *= N
    end

    E + aN*sum
end

# returns the coefficients of h[k+1](eta) = q[k]'(eta), given those of
# h[k](eta), see trunc_exp_uniform
temme_next_coeffs(h::Vector) = [(m + 1)*h[m + 3] for m in 0:(length(h) - 3)]

# returns (-1)^N sum(j=0:N, (-X)^j/j!) for N ~ X >> 1, given
# aN = X^N/N!, from the asymptotic expansion (Watson's lemma) of
#
# 1/N! int(s=0:X, (X - s)^N exp(-s)) = X^N/N! sum(m=1:Inf, m! b[m] X^(1-m))
#
# where the contribution of s > X, (-1)^N exp(-X), is neglected, and
# b[m] are the coefficients of s(w)/X = sum(m, b[m] (w/X)^m), the
# inverse of w = s - N log(1 - s/X), obtained from the differential
# equation (1 + N/X - sigma) sigma' = 1 - sigma for sigma = s/X.
function trunc_exp_alternating(N::Integer, X::T, aN::T) where T
    lam = N/X
    b = T[]
    sum = zero(T)
    fac = one(T) # m!
    Xm = one(T)  # X^(1-m)
    for m in 1:typemax(Int)
        bm = m == 1 ? one(T) : -b[m - 1]
        for i in 1:(m - 1)
            bm += (m - i)*b[i]*b[m - i]
        end
        bm /= (1 + lam)*m
        push!(b, bm)
        fac *= m
        old_sum = sum
        sum += fac*bm*Xm
        sum == old_sum && break
        Xm /= X
    end
    aN*sum
end

# returns P(N,l) = sum(j=N,N-2,...,≥0, l^j/j!) for N ~ Re(l) >> 1 and
# |Im(l)| <= pi, from the Taylor expansion around X = Re(l)
#
# P(N,l) = sum(m=0:Inf, (i Im(l))^m/m! Q(N-m,X))
#
# where Q(K,X) = sum(j=K,K-2,...,≥0, X^j/j!), using P'(N,x) = P(N-1,x).
# Q(N,X) and Q(N-1,X) are obtained from trunc_exp_uniform and
# trunc_exp_alternating, and Q(K-2,X) = Q(K,X) - X^K/K!.
parity_exp_sum(N::Integer, X::Real) = first(parity_exp_sums(N, X))

function parity_exp_sum(N::Integer, l::Complex{T}) where T
    X = real(l)
    (QA, QB, aN) = parity_exp_sums(N, X)
    th = imag(l)
    sum = Complex(QA)
    t = one(l) # (i th)^m/m!
    a = aN     # X^(N-m+2)/(N-m+2)!
    for m in 1:typemax(Int)
        t *= Complex(zero(T), th/m)
        Q = if m == 1
            QB
        elseif iseven(m)
            QA -= a
        else
            QB -= a
        end
        m >= 2 && (a *= (N - m + 2)/X)
        old_sum = sum
        sum += t*Q
        sum == old_sum && m > abs(th) && break
    end
    sum
end

# returns (Q(N,X), Q(N-1,X), X^N/N!) for N ~ X >> 1, see parity_exp_sum
function parity_exp_sums(N::Integer, X::T) where T
    aN = pow_inv_fac(X, N, T)
    e = trunc_exp_uniform(N, X, aN)
    i = trunc_exp_alternating(N, X, aN)
    ((e + i)/2, (e - i)/2, aN)
end
