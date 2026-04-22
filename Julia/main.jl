include("eigenvalue.jl")

println("Muonic Hydrogen Dirac Equation Solver")
println("======================================")
println("Reduced mass m_red = $(m_red * ħc) MeV/c²")
println("Muonic Bohr radius ≈ $(1 / (m_red * α)) fm")
println()

for st in STATES
    λ_exact = dirac_exact_energy(st.n, st.kappa)
    println("State $(st.label):  kappa=$(st.kappa),  λ_exact = $(λ_exact * ħc * 1000) keV")

    λ = find_eigenvalue(st.kappa, st.nodes_expected; λ_exact=λ_exact)

    if λ === nothing
        println("  *** FAILED to find eigenvalue ***")
        continue
    end

    E_keV = λ * ħc * 1000
    E_exact_keV = λ_exact * ħc * 1000
    println("  Numerical λ = $(E_keV) keV")
    println("  Exact     λ = $(E_exact_keV) keV")
    println("  Difference  = $(E_keV - E_exact_keV) keV")
    println()
end

println()
println("Lamb shift (2s_{1/2} - 2p_{1/2}) — finite nucleus only:")
λ_2s = find_eigenvalue(-1, 1; λ_exact=dirac_exact_energy(2, -1))
λ_2p = find_eigenvalue(+1, 0; λ_exact=dirac_exact_energy(2, +1))

if λ_2s !== nothing && λ_2p !== nothing
    ΔE_meV = (λ_2s - λ_2p) * ħc * 1e9
    println("  E(2s) - E(2p_{1/2}) = $(ΔE_meV) meV  [finite nucleus, no VP]")
    println("  (Expected nuclear-size contribution: +3.7 meV)")
end

println()
println("Lamb shift (2s_{1/2} - 2p_{1/2}) — point Coulomb + point Uehling VP:")
# VP shifts eigenvalues by ~530 meV out of ~632,000 meV (0.084%).
# The 2s and 2p VP eigenvalues are only ~205 meV apart, so the default δ_frac=0.15
# gives a scan step (~630 meV) larger than that separation.
# Use δ_frac=0.003 (0.3%) → scan step ~13 meV → cleanly resolves both states.
λ_2s_vp = find_eigenvalue(-1, 1; λ_exact=dirac_exact_energy(2, -1), pot=coulomb_plus_uehling,
                           δ_frac=0.003, n_scan=1000)
λ_2p_vp = find_eigenvalue(+1, 0; λ_exact=dirac_exact_energy(2, +1), pot=coulomb_plus_uehling,
                           δ_frac=0.003, n_scan=1000)

if λ_2s_vp !== nothing && λ_2p_vp !== nothing
    ΔE_meV = (λ_2s_vp - λ_2p_vp) * ħc * 1e9
    println("  E(2s) - E(2p_{1/2}) = $(ΔE_meV) meV  [point nucleus + Uehling VP]")
    println("  (Dominant QED Uehling contribution expected: ≈ -205 meV)")
end
