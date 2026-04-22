include("solver.jl")

# Analytical exact energy for hydrogen-like Dirac atom (point nucleus):
# E_n = m / sqrt(1 + (Zα / (n - |κ| + sqrt(κ²-(Zα)²)))²),  λ = E - m
function dirac_exact_energy(n, kappa, m=m_red)
    Zα = Z * α
    γ  = sqrt(kappa^2 - Zα^2)
    nr = n - abs(kappa)
    E  = m / sqrt(1 + (Zα / (nr + γ))^2)
    return E - m
end

# Grid parameters — logarithmic grid.
# t = ln(r/r_min); dt = log-step.  r_min to r_max spans t ∈ [0, ln(r_max/r_min)].
# Muonic Bohr radius a_μ ≈ 285 fm; 2s node at ~570 fm; decay length ~570 fm.
# r_max = 3000 fm keeps exp(-r_max/570) ≈ 0.005 (no underflow).
# r_match must be > 570 fm so the 2s node is included in outward integration.
const r_min    = 0.0001      # fm  (deep inside nucleus, safe start for log grid)
# r_max: for the 2s state, F/G evolves from negative (large r) to positive (small r),
# so a sign change occurs somewhere in the tail.  The inward integration only converges
# when r_max is far enough that the 1/r asymptotic corrections are negligible.
# Float64 underflows at exp(-708), so κ∞×r_max < 708 → r_max < 403,000 fm.
# Using r_max=100,000 gives exp(-κ∞×r_max)=exp(-175)≈3e-77 (safe) and sub-0.05 meV error.
const r_max    = 100_000.0   # fm
const r_match  = 900.0       # fm  (> 2s node at ~570 fm)
const dt_log   = 0.001       # log-step (halved from 0.002 → 16× lower RK4 error)

# Scan λ over n_scan points in [λ_lo, λ_hi]; return list of sign-change brackets
# where shooting-function changes sign AND node count equals n_nodes_target.
function scan_brackets(kappa, n_nodes_target, λ_lo, λ_hi;
                       n_scan=200, pot=V)
    λs = range(λ_lo, λ_hi, length=n_scan)
    brackets = Tuple{Float64,Float64}[]
    d_prev, n_prev = shooting_function(λs[1], kappa, dt_log, r_min, r_max, r_match, pot)
    for i in 2:length(λs)
        d_curr, n_curr = shooting_function(λs[i], kappa, dt_log, r_min, r_max, r_match, pot)
        if sign(d_prev) != sign(d_curr) && n_curr == n_nodes_target
            push!(brackets, (λs[i-1], λs[i]))
        end
        d_prev, n_prev = d_curr, n_curr
    end
    return brackets
end

function bisect_eigenvalue(kappa, λ_a, λ_b; tol=1e-12, max_iter=200, pot=V)
    d_a, _ = shooting_function(λ_a, kappa, dt_log, r_min, r_max, r_match, pot)
    d_b, _ = shooting_function(λ_b, kappa, dt_log, r_min, r_max, r_match, pot)
    @assert sign(d_a) != sign(d_b)  "bracket does not straddle a root"

    λ_mid = (λ_a + λ_b) / 2
    for _ in 1:max_iter
        λ_mid = (λ_a + λ_b) / 2
        abs(λ_b - λ_a) < tol && break
        d_mid, _ = shooting_function(λ_mid, kappa, dt_log, r_min, r_max, r_match, pot)
        if sign(d_mid) == sign(d_a)
            λ_a, d_a = λ_mid, d_mid
        else
            λ_b, d_b = λ_mid, d_mid
        end
    end
    return λ_mid
end

# Find eigenvalue for a given (kappa, n_nodes_expected) by scanning then bisecting.
function find_eigenvalue(kappa, n_nodes_expected;
                         λ_exact = dirac_exact_energy(2, kappa),
                         δ_frac  = 0.15,
                         n_scan  = 300,
                         pot     = V)
    # Build search window around the analytical estimate.
    # λ is negative; (1+δ) is less negative, (1-δ) is more negative.
    λ_lo = λ_exact * (1 + δ_frac)
    λ_hi = λ_exact * (1 - δ_frac)
    if λ_lo > λ_hi; λ_lo, λ_hi = λ_hi, λ_lo; end

    brackets = scan_brackets(kappa, n_nodes_expected, λ_lo, λ_hi;
                              n_scan=n_scan, pot=pot)
    if isempty(brackets)
        @warn "No bracket found for kappa=$kappa, nodes=$n_nodes_expected in [$λ_lo, $λ_hi]"
        return nothing
    end
    if length(brackets) > 1
        @warn "Multiple brackets for kappa=$kappa, nodes=$n_nodes_expected; using first"
    end

    λ_a, λ_b = brackets[1]
    return bisect_eigenvalue(kappa, λ_a, λ_b; pot=pot)
end
