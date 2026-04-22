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
println("Lamb shift (2s_{1/2} - 2p_{1/2}) estimation:")
λ_2s = find_eigenvalue(-1, 1; λ_exact=dirac_exact_energy(2, -1))
λ_2p = find_eigenvalue(+1, 0; λ_exact=dirac_exact_energy(2, +1))

if λ_2s !== nothing && λ_2p !== nothing
    # Point-nucleus Lamb shift (purely from finite nuclear size, no QED yet)
    ΔE_keV = (λ_2s - λ_2p) * ħc * 1000
    println("  E(2s) - E(2p_{1/2}) = $(ΔE_keV) keV  [finite-nucleus potential]")
    println("  (Nuclear finite-size contribution expected ≈ +3.7 meV; total measured Lamb shift ≈ -205 meV after QED)")
end
