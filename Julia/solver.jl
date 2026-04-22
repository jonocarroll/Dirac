include("potential.jl")

# Radial Dirac equations on a LOGARITHMIC grid.
# Substitution t = ln(r), dr = r dt  transforms the singular κ/r terms:
#   dG/dt = r × dG/dr = -κG + r(λ+2m-V)F
#   dF/dt = r × dF/dr =  κF - r(λ-V)G
# No 1/r singularity remains; safe to integrate from t_min = ln(r_min).

@inline function dirac_log_rhs(r, G, F, kappa, λ, m, Vr)
    rterm_G = r * (λ + 2m - Vr)
    rterm_F = r * (λ - Vr)
    dG = -kappa * G + rterm_G * F
    dF =  kappa * F - rterm_F * G
    return dG, dF
end

function rk4_log_step(r, G, F, dt, kappa, λ, m, pot)
    V1 = pot(r)
    k1G, k1F = dirac_log_rhs(r, G, F, kappa, λ, m, V1)

    r2 = r * exp(dt / 2)
    V2 = pot(r2)
    k2G, k2F = dirac_log_rhs(r2, G + dt/2*k1G, F + dt/2*k1F, kappa, λ, m, V2)
    k3G, k3F = dirac_log_rhs(r2, G + dt/2*k2G, F + dt/2*k2F, kappa, λ, m, V2)

    r4 = r * exp(dt)
    V4 = pot(r4)
    k4G, k4F = dirac_log_rhs(r4, G + dt*k3G, F + dt*k3F, kappa, λ, m, V4)

    Gnew = G + dt/6 * (k1G + 2k2G + 2k3G + k4G)
    Fnew = F + dt/6 * (k1F + 2k2F + 2k3F + k4F)
    return Gnew, Fnew
end

# Regular initial conditions at r→0 on the log grid.
# On the log grid the κ/r singularity becomes a constant term (−κG, +κF),
# so regularity at t→−∞ (r→0) requires:
#   κ < 0: exp(−κ t)=exp(+|κ|t) → ∞ for G unless G₀=0, so set F₀=0 too
#         → Actually: d/dt[G]=−κG → G~exp(−κt)=exp(|κ|t) GROWS backward → ok forward
#   The correct regularity analysis: propagating backward (t→−∞), exp(−κt)→∞ for κ>0
#   and exp(+κt)→∞ for κ<0. So the regular forward-integration initial conditions are:
#     κ < 0  →  G0 = 1,  F0 = 0
#     κ > 0  →  G0 = ε (negligible),  F0 = 1
# For κ=-2: (γ+κ)/(Zα) = 0 exactly, so old Coulomb init also gave F0=0. ✓
# For κ=-1: old init gave F0≈-0.0037 ≈ 0. ✓ (near-correct)
# For κ=+1: old init gave G0=1, F0=274. ✗ (completely wrong)
function small_r_init(r, kappa)
    # Use the exact Coulomb-singularity power-law at r_min:
    #   G ~ r^γ,  F ~ (γ+κ)/(Zα) × r^γ
    # where γ = sqrt(κ²-(Zα)²).
    # For |κ|=1 (Z=1): γ ≈ 1 - (Zα)²/2 ≈ 0.99997, so r^γ ≈ r.
    # For |κ|=2:       γ ≈ 2 - (Zα)²/8 ≈ 1.99997, so r^γ ≈ r².
    # Using these gives pure physical solution with no unphysical admixture.
    Zα    = Z * α
    γ     = sqrt(kappa^2 - Zα^2)
    G0    = r^γ
    F0    = (γ + kappa) / Zα * G0
    return G0, F0
end

# Asymptotic large-r solution:
#   G ~ exp(-κ∞ r),  F ~ (E-m)/κ∞ × exp(-κ∞ r)
# where κ∞ = sqrt(m²-E²).  Both signs of κ give F/G = (E-m)/κ∞ < 0 (bound state).
function large_r_init(r, λ, m)
    E   = λ + m
    κ∞  = sqrt(max(m^2 - E^2, 0.0))
    decay = exp(-κ∞ * r)
    ratio = (E - m) / κ∞      # always negative for bound states
    G0  = decay
    F0  = ratio * decay
    return G0, F0
end

# Integrate outward from r_min to r_match using RK4 on the log grid.
# Returns (G, F) at r_match and the number of sign changes in G (nodes).
function integrate_out(r_min, r_match, dt, kappa, λ, m, pot)
    r = r_min
    G, F = small_r_init(r, kappa)
    nodes  = 0
    G_prev = G

    t_end = log(r_match / r_min)
    t     = 0.0
    while t + dt <= t_end + dt/2
        G, F = rk4_log_step(r, G, F, dt, kappa, λ, m, pot)
        t += dt
        r  = r_min * exp(t)
        if G * G_prev < 0; nodes += 1; end
        G_prev = G
    end
    # Final partial step to land exactly at r_match (eliminates O(dt) match-point jitter).
    dt_rem = t_end - t
    if abs(dt_rem) > 1e-15
        G, F = rk4_log_step(r, G, F, dt_rem, kappa, λ, m, pot)
    end
    return G, F, nodes
end

function integrate_in(r_max, r_match, dt, kappa, λ, m, pot)
    r = r_max
    G, F = large_r_init(r, λ, m)

    t_end = log(r_match / r_max)   # negative
    t     = 0.0
    while t - dt >= t_end - dt/2
        G, F = rk4_log_step(r, G, F, -dt, kappa, λ, m, pot)
        t -= dt
        r  = r_max * exp(t)
    end
    # Final partial step to land exactly at r_match.
    dt_rem = t - t_end   # positive: distance still to go inward
    if abs(dt_rem) > 1e-15
        G, F = rk4_log_step(r, G, F, -dt_rem, kappa, λ, m, pot)
    end
    return G, F
end

# Returns (discontinuity, node_count).
# Discontinuity = mismatch in F/G at the match point:
#   disc = (F_out/G_out) - (F_in/G_in)
# A zero of disc at the correct eigenvalue.
function shooting_function(λ, kappa, dt, r_min, r_max, r_match, pot)
    m = m_red
    G_out, F_out, nodes = integrate_out(r_min, r_match, dt, kappa, λ, m, pot)
    G_in,  F_in         = integrate_in( r_max, r_match, dt, kappa, λ, m, pot)

    if abs(G_out) < 1e-30 || abs(G_in) < 1e-30
        return 1e10, nodes
    end

    disc = (F_out / G_out) - (F_in / G_in)
    return disc, nodes
end
