# Physical constants in units where hbar*c = 197.3269631 MeV·fm
# All masses in fm^{-1}, energies in fm^{-1}, distances in fm

const ħc       = 197.3269631        # MeV·fm
const α        = 0.0072973525376    # fine structure constant
const m_proton = 938.272013  / ħc   # fm^{-1}
const m_muon   = 105.6583755 / ħc   # fm^{-1}  (real muon mass)
const m_red    = (m_muon * m_proton) / (m_muon + m_proton)

# Z=1 for hydrogen
const Z = 1

# Proton RMS charge radius (CODATA); uniform-sphere outer radius = R_rms * sqrt(5/3)
# because for a uniform sphere <r²> = (3/5)R², so R_rms = R_sphere * sqrt(3/5).
const R_rms = 0.84184              # fm  (proton RMS charge radius)
const R_nuc = R_rms * sqrt(5.0/3.0)   # fm  (sphere radius giving correct R_rms)

# Quantum numbers for states we care about
# kappa = -(j+1/2) for j=l+1/2, kappa = +(j+1/2) for j=l-1/2
# 2s_{1/2}: n=2, l=0, j=1/2  => kappa = -1
# 2p_{1/2}: n=2, l=1, j=1/2  => kappa = +1
# 2p_{3/2}: n=2, l=1, j=3/2  => kappa = -2
const STATES = [
    (n=2, kappa=-1, label="2s_{1/2}", nodes_expected=1),
    (n=2, kappa=+1, label="2p_{1/2}", nodes_expected=0),
    (n=2, kappa=-2, label="2p_{3/2}", nodes_expected=0),
]
