# Wiggler lattices from the literature, for the CSR tests
# (test/csr/wiggler_test.jl). One function per wiggler, named after the
# paper and the table or figure its parameters come from. Each returns
#   (; line, species, E, Bw, lambda_w, n_period, theta0, K, chamber,
#      source)
# with `line` a Beamline ready for `track!(bunch, line; csr = ...)`.
#
# Field model (all lattices): planar wiggler with
#   B(s) = Bw cos(kw s),  kw = 2 pi / lambda_w,
# so the orbit is x(s) = xa (1 - cos kw s) with zero angle and zero
# offset at both ends and peak angle theta0 = K / gamma (Stupakov &
# Zhou, SLAC-PUB-14332, Eq. 13; Wu et al., PRST-AB 6, 040701). Each
# period is cut into `npiece` sector bends; each bend carries the
# field averaged over its length,
#   <B> = Bw [sin(kw s2) - sin(kw s1)] / (kw (s2 - s1)),
# and curvature g = <B> / (B rho). The bend angles then add up to the
# exact orbit angle at every piece boundary, but the angle is linear
# in between, which lowers <theta^2> (and the slippage, i.e. K):
#   npiece = 8:  K_eff / K = 0.950 (lambda_1 9.42 vs 10.41 um,
#                cooler wiggler), so theory ~ theta0^2 is 10% off;
#   npiece = 32: K_eff / K = 0.997 (wiggler_K_eff in test/csr/utils.jl).
# Default 32. Keep each bend at <~0.1 rad (CSR chord spline limit);
# all lattices here are far below (largest: Blednykh2022_Table2,
# 0.0084 rad at npiece = 32).
#
# `chamber` is metadata only. BeamTracking's CSR models two parallel
# plates (`CSRSettings(n_shield_images, beam_chamber_height)`, the
# full gap). A rectangular a x b chamber is approximated by plates
# with gap b (the n1 = 0 modes); round pipes have no direct model.
#
# Several papers disagree with themselves or each other; every such
# choice is marked "CHOICE" below.
#
# Keywords of every function: `npiece`, `after` (see wl_result) and
# `n_period`, which overrides the paper's number
# of periods: tests use shorter wigglers where the quantity tested
# does not depend on the length (resonance frequency, steady-state
# wake), and say so.

using BeamTracking, Beamlines, AtomicAndPhysicalConstants

const WL_MC_E = 1.70450905e-3   # m_e c / e [T m], for K <-> B

# Sinusoidal wiggler of n_period periods; field Bw [T] at energy E
# [eV] (total) of `species`. Returns the vector of SBends.
function wl_sin_wiggler(species, E, Bw, lambda_w, n_period;
                        npiece = 32)
  brho = abs(Beamlines.E_to_R(species, E))
  kw = 2pi / lambda_w
  ds = lambda_w / npiece
  els = LatElement[]
  for i in 0:(n_period * npiece - 1)
    s1, s2 = i * ds, (i + 1) * ds
    bavg = Bw * (sin(kw * s2) - sin(kw * s1)) / (kw * ds)
    g = bavg / brho
    push!(els, SBend(L = ds, g_ref = g, Kn0 = g))
  end
  return els
end

# Common return value: Beamline plus the parameters it was built
# from. K = e Bw lambda_w / (2 pi m c); theta0 = K / gamma. `after`:
# elements appended after the wiggler (e.g. an exit drift).
function wl_result(species, E, Bw, lambda_w, n_period, chamber,
                   source; npiece, after = ())
  line = Beamline([wl_sin_wiggler(species, E, Bw, lambda_w, n_period;
                                  npiece); collect(LatElement, after)];
                  E_ref = E, species_ref = species)
  gamma = E / (massof(species))
  K = Bw * lambda_w / (2pi * WL_MC_E)
  return (; line, species, E, Bw, lambda_w, n_period,
          theta0 = K / gamma, K, chamber, source)
end

# ---------------------------------------------------------------
# EIC ring-based cooler damping wiggler (149.8 MeV electrons)
# ---------------------------------------------------------------

# A. Blednykh, M. Blaskiewicz, D. Zhou, "Coherent wiggler radiation
# impedance at the storage ring cooler for the EIC project",
# BNL-223400-2022-TECH (Blednykh2022_ESR-CSR-impedance.pdf).
# Inputs of the impedance plotted in Fig. 2 (text above Table 2):
# E = 149.8 MeV, Bw = 1.9 T, lambda_w = 0.048 m, N_p = 158,
# chamber a = 45 mm (full horizontal) x b = 15 mm (full vertical).
# CHOICE: N_p = 158 taken as periods (S&Z's N_u, as Fig. 2 uses it
# in Eq. 2); 7.584 m long. First plate resonance (n1 = 0, n2 = 1):
# 11.1 GHz in the paper.
Blednykh2022_Fig2(; npiece = 32, n_period = 158, after = ()) =
  wl_result(Species("electron"), 149.8e6, 1.9, 0.048, n_period,
            (; shape = :rectangular, a = 0.045, b = 0.015),
            "Blednykh et al., BNL-223400-2022-TECH, Fig. 2"; npiece, after)

# Same report, Table 2 ("Damping wiggler and chamber parameters"):
# Bw = 2.8 T, L = 7.44 m, bending radius 0.246 m, lambda_w = 48 mm,
# "Number of poles N_p 155", a = 45 mm, b = 15 mm. Energy 149.8 MeV
# from the text.
# CHOICE: 155 periods, since 7.44 m / 0.048 m = 155 exactly.
# Inconsistent in the table: rho = 0.246 m at 149.8 MeV means a peak
# field of 2.03 T, not 2.8 T (2.8 T gives rho = 0.178 m).
Blednykh2022_Table2(; npiece = 32, n_period = 155, after = ()) =
  wl_result(Species("electron"), 149.8e6, 2.8, 0.048, n_period,
            (; shape = :rectangular, a = 0.045, b = 0.015),
            "Blednykh et al., BNL-223400-2022-TECH, Table 2"; npiece, after)

# H. Zhao, J. Kewisch, M. Blaskiewicz, A. Fedotov, "Ring-based
# electron cooler for high energy beam cooling", PRAB 24, 043501
# (2021) (Zhao2021_EIC-ESR.pdf), Table II: electron cooling beam
# energy 149.8 MeV, wiggler field 1.88 T, length of wiggler 7.44 m,
# bend radius of wiggler 0.246 m, "Poles in wiggler 158", wiggler
# period 4.8 cm, 16 wiggler magnets (this is one of them).
# CHOICE: 155 periods from length / period; the table's 158 "poles"
# does not fit 7.44 m at 4.8 cm. rho = 0.246 m again implies 2.03 T
# (1.88 T gives rho = 0.266 m). No chamber given here; the paper's
# CSR impedance (Fig. 8) is with shielding, gap not in Table II.
Zhao2021_TableII(; npiece = 32, n_period = 155, after = ()) =
  wl_result(Species("electron"), 149.8e6, 1.88, 0.048, n_period,
            (; shape = :unknown),
            "Zhao et al., PRAB 24, 043501 (2021), Table II"; npiece, after)

# ---------------------------------------------------------------
# Damping-ring wigglers: J. Wu, G. V. Stupakov, T. O. Raubenheimer,
# Z. Huang, "Impact of the wiggler coherent synchrotron radiation
# impedance on the beam instability and damping ring optimization",
# PRST-AB 6, 104404 (2003) (Wu2003_wiggler-stability.pdf), Table I.
# The table gives the TOTAL wiggler length of each ring (all
# wigglers together), a round pipe radius, and the energy. The
# companion impedance paper (Wu2003_wiggler-csr-impedanc.pdf, PRST-AB
# 6, 040701) gives no wiggler parameters of its own.
# CHOICE: one continuous wiggler of round(L_w / lambda_w) periods;
# the real rings split it into several wigglers between other
# elements. Species: electrons (sign of the field is irrelevant).
# ---------------------------------------------------------------

# NLC main damping ring: E = 1.98 GeV, Bw = 2.15 T, lambda_w = 0.27 m,
# L_w = 46.24 m (171.3 periods -> 171), pipe radius 1.6 cm.
Wu2003_NLC(; npiece = 32, n_period = round(Int, 46.24 / 0.27),
           after = ()) =
  wl_result(Species("electron"), 1.98e9, 2.15, 0.27, n_period,
            (; shape = :round, radius = 0.016),
            "Wu et al., PRST-AB 6, 104404 (2003), Table I, NLC"; npiece, after)

# TESLA damping ring: E = 5 GeV, Bw = 1.5 T, lambda_w = 0.4 m,
# L_w = 432 m (1080 periods), pipe radius 2 cm. Large: 34560 bends at
# npiece = 32.
Wu2003_TESLA(; npiece = 32, n_period = round(Int, 432 / 0.4),
             after = ()) =
  wl_result(Species("electron"), 5e9, 1.5, 0.4, n_period,
            (; shape = :round, radius = 0.02),
            "Wu et al., PRST-AB 6, 104404 (2003), Table I, TESLA";
            npiece, after)

# KEK ATF prototype damping ring: E = 1.3 GeV, Bw = 1.88 T,
# lambda_w = 0.4 m, L_w = 21.2 m (53 periods), pipe radius 1.2 cm.
Wu2003_ATF(; npiece = 32, n_period = round(Int, 21.2 / 0.4),
           after = ()) =
  wl_result(Species("electron"), 1.3e9, 1.88, 0.4, n_period,
            (; shape = :round, radius = 0.012),
            "Wu et al., PRST-AB 6, 104404 (2003), Table I, ATF"; npiece, after)

# ---------------------------------------------------------------
# G. Stupakov, D. Zhou, "Longitudinal impedance due to coherent
# undulator radiation in a rectangular waveguide", SLAC-PUB-14332
# (2010) (Stupakov2010_undulator-impedance.pdf), Sec. VI: "a wiggler
# with parameters similar to those of a section of the KEKB wiggler
# in the low energy ring": lambda_w = 1.087 m, theta0 = 1.1e-2
# ("corresponds to K = 76.57 and gamma = 6850"), N_u = 10; square
# pipe of side 94 mm (Fig. 2) and 100 mm x 20 mm (Fig. 3).
# Built from K and gamma: E = gamma m c^2 = 3.50 GeV,
# Bw = 2 pi (m c / e) K / lambda_w = 0.754 T; theta0 = K / gamma =
# 0.01118 (the paper rounds to 1.1e-2).
# CHOICE: positrons (the KEKB low energy ring stores positrons; the
# paper does not say). `chamber` holds the Fig. 3 pipe; Fig. 2 uses
# a = b = 0.094. The SuperKEKB wiggler of Sec. VII is not included:
# it is built from field data shown only as a figure (Fig. 4,
# "private communication").
function Stupakov2010_KEKB(; npiece = 32, n_period = 10, after = ())
  sp = Species("positron")
  K, gamma, lw = 76.57, 6850.0, 1.087
  return wl_result(sp, gamma * massof(sp), 2pi * WL_MC_E * K / lw,
                   lw, n_period, (; shape = :rectangular, a = 0.100,
                            b = 0.020),
                   "Stupakov & Zhou, SLAC-PUB-14332, Sec. VI"; npiece, after)
end
