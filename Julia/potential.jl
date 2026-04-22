include("constants.jl")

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

# Default: use finite-size potential (important for muonic hydrogen)
const V = coulomb_finite
