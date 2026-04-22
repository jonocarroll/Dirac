include("constants.jl")
using QuadGK

# Coulomb potential V(r) = -Z*α/r  (point nucleus)
@inline coulomb_point(r) = -Z * α / r

# Finite-size nuclear potential using uniform sphere model.
# Inside the nucleus (r < R_nuc): V(r) = -(Z*α/2R)[3 - (r/R)^2]
# Outside (r >= R_nuc): V(r) = -Z*α/r
@inline function coulomb_finite(r)
    if r < R_nuc
        return -(Z * α / (2 * R_nuc)) * (3 - (r / R_nuc)^2)
    else
        return -Z * α / r
    end
end

# Uehling potential — one-loop electron vacuum polarization correction.
# V_U(r) = -(2α/3π)(Zα/r) K(2m_e r)
# K(x) = ∫_1^∞ e^{-xt} (1 + 1/(2t²)) √(t²-1)/t² dt
#
# Substitution t = cosh(s) removes the √(t²-1) singularity at t=1 and gives a
# smooth integrand on [0,∞) with super-exponential decay:
#   K(x) = ∫_0^∞ e^{-x·cosh(s)} (1 + 1/(2·cosh²(s))) · tanh²(s) ds
const m_electron = 0.51099895 / ħc   # fm^{-1}

function uehling_K(x::Float64)
    x ≤ 0.0 && return 0.0
    # Upper limit: integrand ~ exp(-x·e^s/2), negligible once x·cosh(s) ≫ 1
    s_max = x > 1e-4 ? min(acosh(max(500.0 / x, 1.001)), 30.0) : 30.0
    val, _ = quadgk(
        s -> begin
            c = cosh(s)
            exp(-x * c) * (1.0 + 0.5 / c^2) * tanh(s)^2
        end,
        0.0, s_max; rtol=1e-10, atol=0.0)
    return val
end

# Cache on a log-spaced grid to avoid repeated quadrature calls during integration.
const _N_uehling   = 4000
const _x_uehling   = exp.(range(log(1e-6), log(1200.0), length=_N_uehling))
const _K_uehling   = uehling_K.(_x_uehling)

function uehling_K_fast(x::Float64)
    x ≤ _x_uehling[1]   && return uehling_K(x)   # below table: evaluate directly
    x ≥ _x_uehling[end] && return 0.0             # above table: exponentially negligible
    # log-linear interpolation
    lo = searchsortedfirst(_x_uehling, x) - 1
    lo = clamp(lo, 1, _N_uehling - 1)
    hi = lo + 1
    t  = (log(x) - log(_x_uehling[lo])) / (log(_x_uehling[hi]) - log(_x_uehling[lo]))
    return _K_uehling[lo] * (1-t) + _K_uehling[hi] * t
end

function uehling_point(r)
    x = 2.0 * m_electron * r
    return -(2α / (3π)) * (Z * α / r) * uehling_K_fast(x)
end

# Potentials for the pure point-nucleus + point-VP Lamb shift calculation
coulomb_plus_uehling(r) = coulomb_point(r) + uehling_point(r)

# Default: use finite-size potential (important for muonic hydrogen)
const V = coulomb_finite
