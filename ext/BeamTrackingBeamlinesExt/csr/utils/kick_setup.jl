# Per-step constants: kick coefficient and reference-energy ramp.

"""
    csr_kick_coef(species, gamma, ds; bmad_compat = false)

Prefactor of the CSR kick for a step of length `ds`. Multiplies (bin
charge [C], unsigned) × (kernel).

Default: `Δpz = ΔE / (β² E)` with `ΔE = |q| e E_z ds` and `E_z =
(1/4πε₀)` × (kernel ⋆ charge), which gives `ds * r_e * |q| /
(rel_mass * e * β² * γ)` (`q` in units of `e`, `rel_mass = m /
m_e`). `bmad_compat = true`: Bmad's `ds * r_c / (rel_mass * e * |q| *
γ)` with `r_c = r_e q² / rel_mass`, i.e. `β²/rel_mass` times the
default. Errors unless `gamma > 1`
(NaN fails).

# Arguments
- `species`: particle species, an AtomicAndPhysicalConstants
  `Species` (e.g. `Species("electron")`); errors if its charge is
  zero.
- `gamma`: Lorentz factor of the reference particle.
- `ds`: step length [m]; `csr_binned_kick` passes its `ds` scaled by
  `L_chord / L` of the kick element.
- `bmad_compat`: callers pass `params.bmad_compat` (`CSRSettings`).

`gamma` and `ds` may be ForwardDiff `Dual` or GTPSA TPS: they are
scalarized (`Beamlines.scalarize`), and the prefactor is a real
number.

# Returns
- the prefactor (a number).
"""
function csr_kick_coef(species::Species, gamma, ds;
                       bmad_compat::Bool = false)
  gamma = Beamlines.scalarize(gamma)
  ds = Beamlines.scalarize(ds)
  gamma > 1 || error("csr_kick_coef: gamma must be > 1 (got $gamma)")
  rel_mass = massof(species) / M_ELECTRON
  q = chargeof(species)
  q == 0 && error("csr_kick_coef: species has zero charge")
  if bmad_compat
    r_c = R_ELECTRON * q^2 / rel_mass
    return ds * r_c / (rel_mass * E_CHARGE * abs(q) * gamma)
  end
  beta2 = 1 - 1 / gamma^2
  return ds * R_ELECTRON * abs(q) / (rel_mass * E_CHARGE * beta2 *
                                     gamma)
end
