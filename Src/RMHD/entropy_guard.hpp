#pragma once

#include <cmath>

#if defined(__GNUC__) && !defined(_OPENACC) && !defined(_OPENMP)
#define ENTROPY_INLINE inline __attribute__((always_inline))
#else
#define ENTROPY_INLINE inline
#endif

// Local orthonormal fluid entropy test shared by HLLC and HLLD.
// EW includes the full Powell correction. DC tests the fluid subproblem after
// GLM_Solve; CT tests the subproblem with a common staggered normal field.
// The excluded DC/CT flux components are preserved exactly.
//
// Switch to same-state HLL only when the candidate clearly violates the entropy
// inequality and HLL clearly satisfies it. Geometry factors and sources enter
// later in RHS: this test does not establish full reconstruction/CT/RK entropy
// stability. Requires ideal EOS and the reduced-energy convention.
#pragma omp declare target
namespace EntropyGuard {

// Components participating in the fluid entropy pair. In DC, the first eight
// entries are RMHD variables; the GLM scalar and normal B belong to cleaning.
#pragma acc routine seq
ENTROPY_INLINE bool fluid_component(int n, int dir)
{
  #if DIVB_CONTROL == DIV_CLEANING
  return n < 8 && n != BX1 + dir;
  #elif DIVB_CONTROL == CONSTRAINED_TRANSPORT
  return n < NFLX && n != BX1 + dir;
  #else
  return n < NFLX;
  #endif
}

// Finite zero-field states have zero magnetic entropy variables. Keep all
// excluded flux components unchanged; diagnostics always use the general path.
#pragma acc routine seq
template<bool hydro>
ENTROPY_INLINE bool active_component(int n, int dir)
{
  return fluid_component(n, dir) && (!hydro || n < BX1 || n > BX3);
}

struct CompactPair {
  double jump[NFLX]{};
  double offset = 0.0;
  double base_scale = 0.0;
};
#pragma acc routine seq
template<int dir>
ENTROPY_INLINE void compact_pair(const double *vl, const double *vr,
                                 const double *ul, const double *ur,
                                 double bn, double pl, double pr,
                                 const RunConfig &rc, CompactPair &pair)
{
#if DIVB_CONTROL != EIGHT_WAVES
  // DC and CT use the common reconstructed/staggered normal field.
  bn = vl[BX1 + dir];
#endif

  const double a_left = ul[RHO] / vl[PRS];
  const double a_right = ur[RHO] / vr[PRS];
  const double beta_left = vl[RHO] / vl[PRS];
  const double beta_right = vr[RHO] / vr[PRS];

  double v2_left = 0.0;
  double v2_right = 0.0;
  double vb_left = 0.0;
  double vb_right = 0.0;
  for (int j = 0; j < 3; ++j) {
    v2_left += vl[VX1 + j] * vl[VX1 + j];
    v2_right += vr[VX1 + j] * vr[VX1 + j];
    vb_left += vl[VX1 + j] * vl[BX1 + j];
    vb_right += vr[VX1 + j] * vr[BX1 + j];
  }

  const double pressure_ratio = vr[PRS] / vl[PRS];
  const double density_ratio = vr[RHO] / vl[RHO];
  // log1p preserves small jumps when a ratio is close to one.
  const double log_pressure_ratio = std::fabs(pressure_ratio - 1.0) < 0.125
      ? std::log1p((vr[PRS] - vl[PRS]) / vl[PRS])
      : std::log(pressure_ratio);
  const double log_density_ratio = std::fabs(density_ratio - 1.0) < 0.125
      ? std::log1p((vr[RHO] - vl[RHO]) / vl[RHO])
      : std::log(density_ratio);

  pair.jump[RHO] = beta_right - beta_left - (a_right - a_left)
      - (log_pressure_ratio - rc.gamma * log_density_ratio)
          / (rc.gamma - 1.0);
  pair.jump[ENG] = -(a_right - a_left);

  const double k_left = a_left * pl * vl[VX1 + dir];
  const double k_right = a_right * pr * vr[VX1 + dir];
  const double phi_left = a_left * vb_left;
  const double phi_right = a_right * vb_right;
  pair.offset = -(k_right - k_left) + bn * (phi_right - phi_left);

  // Include absolute constituent magnitudes to scale the residual tolerance.
  pair.base_scale = std::fabs(k_left) + std::fabs(k_right)
      + std::fabs(bn) * (std::fabs(phi_left) + std::fabs(phi_right));

  for (int j = 0; j < 3; ++j) {
    pair.jump[MX1 + j] =
        a_right * vr[VX1 + j] - a_left * vl[VX1 + j];
    if (fluid_component(BX1 + j, dir)) {
      pair.jump[BX1 + j] =
          a_right * ((1.0 - v2_right) * vr[BX1 + j]
                     + vb_right * vr[VX1 + j])
          - a_left * ((1.0 - v2_left) * vl[BX1 + j]
                      + vb_left * vl[VX1 + j]);
    }
  }
}
#pragma acc routine seq
ENTROPY_INLINE double compact_residual(const CompactPair &pair,
                                       const double *flux, double &scale)
{
  double residual = pair.offset;
  scale = pair.base_scale;
  for (int n = 0; n < NFLX; ++n) {
    const double term = pair.jump[n] * flux[n];
    residual += term;
    scale += std::fabs(term);
  }
  return residual;
}


#pragma acc routine seq
template<int dir>
ENTROPY_INLINE bool apply_flux(const double *vl, const double *vr,
                               const double *ul, const double *ur,
                               const double *fl, const double *fr,
                               double sl, double sr, double bn, double *flux,
                               const RunConfig &rc, double pl, double pr)
{
#if DIVB_CONTROL != EIGHT_WAVES
  // DC/CT fluid entropy checks require a shared normal field.
  if (vl[BX1 + dir] != vr[BX1 + dir]) return false;
#if DIVB_CONTROL == DIV_CLEANING
  if (vl[PSI_GLM] != vr[PSI_GLM]) return false;
#endif
#endif

  CompactPair pair;
  compact_pair<dir>(vl, vr, ul, ur, bn, pl, pr, rc, pair);

  double scale;
  const double residual = compact_residual(pair, flux, scale);
  constexpr double eps = 512.0 * 2.220446049250313080847263336181640625e-16;

  // Leave the candidate untouched unless its violation exceeds roundoff.
  if (!std::isfinite(residual) || !(residual > eps * scale + 1.e-25)) {
    return false;
  }

  const double wave_left = MIN(sl, 0.0);
  const double wave_right = MAX(sr, 0.0);
  const double inverse_wave_span = 1.0 / (wave_right - wave_left);
  double hll[NFLX];
  for (int n = 0; n < NFLX; ++n) {
    hll[n] = fluid_component(n, dir)
        ? (wave_left * wave_right * (ur[n] - ul[n])
           + wave_right * fl[n] - wave_left * fr[n]) * inverse_wave_span
        : flux[n];
  }

  double hll_scale;
  const double hll_residual = compact_residual(pair, hll, hll_scale);
  const double tolerance =
      eps * (scale + hll_scale - pair.base_scale) + 1.e-25;

  // Switch only when HLL is independently certified to satisfy the bound.
  if (!std::isfinite(hll_residual)
      || !(residual > tolerance && hll_residual < -tolerance)) {
    return false;
  }

  for (int n = 0; n < NFLX; ++n) {
    flux[n] = hll[n];
  }
  return true;
}

ENTROPY_INLINE double total_pressure(const double *v)
{
  double b2 = 0.0;
  double v2 = 0.0;
  double vb = 0.0;
  for (int j = 0; j < 3; ++j) {
    b2 += v[BX1 + j] * v[BX1 + j];
    v2 += v[VX1 + j] * v[VX1 + j];
    vb += v[BX1 + j] * v[VX1 + j];
  }
  return v[PRS] + 0.5 * (b2 * (1.0 - v2) + vb * vb);
}

#pragma acc routine seq
ENTROPY_INLINE bool apply_flux(const double *vl, const double *vr,
                               const double *ul, const double *ur,
                               const double *fl, const double *fr,
                               double sl, double sr, double bn, double *flux,
                               int dir, const RunConfig &rc)
{
  const double pressure_left = total_pressure(vl);
  const double pressure_right = total_pressure(vr);
  if (dir == 0) {
    return apply_flux<0>(vl, vr, ul, ur, fl, fr, sl, sr, bn, flux, rc,
                        pressure_left, pressure_right);
  }
  if (dir == 1) {
    return apply_flux<1>(vl, vr, ul, ur, fl, fr, sl, sr, bn, flux, rc,
                        pressure_left, pressure_right);
  }
  return apply_flux<2>(vl, vr, ul, ur, fl, fr, sl, sr, bn, flux, rc,
                       pressure_left, pressure_right);
}
} // namespace EntropyGuard
#pragma omp end declare target
#undef ENTROPY_INLINE
