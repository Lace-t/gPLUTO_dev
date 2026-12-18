#include "gpluto.hpp"

#if PHYSICS == RMHD && EOS == IDEAL
namespace RMHD_HLLEM {

#pragma omp declare target
// Fixed-normal-field Jacobians, in local coordinates. Scale primitive and
// conserved components before factoring dU/dV (the speed eigenvalues are unchanged).
struct FaceJacobian {
  double v[3], B[3], rho, p, gamma, w2, vB, B2, rho_h, total_h;
  double scale[7];
};

struct DenseJacobian : FaceJacobian {
  double lu[7][7], flux[7][7];
  int pivot[7];

  #pragma acc routine seq
  void derivatives(int column, double *du, double *df) const
  {
    const double w = sqrt(w2);
    const double h_gamma = gamma/(gamma - 1.0);
    const double v2 = v[0]*v[0] + v[1]*v[1] + v[2]*v[2];
    const double fluid_energy = rho_h*w2;
    const double D = rho*w;
    const double dv[3] = {double(column == 0), double(column == 1), double(column == 2)};
    const double dB[3] = {0.0, double(column == 3), double(column == 4)};
    const double drho = (column == 5 ? rho : 0.0);
    const double dp = (column == 6 ? rho_h : 0.0);
    const double vdv = v[0]*dv[0] + v[1]*dv[1] + v[2]*dv[2];
    const double BdB = B[1]*dB[1] + B[2]*dB[2];
    const double dvB = B[0]*dv[0] + B[1]*dv[1] + B[2]*dv[2] + v[1]*dB[1] + v[2]*dB[2];
    const double d_fluid_energy = w2*(drho + h_gamma*dp + 2.0*fluid_energy*vdv);
    const double d_pt = dp + BdB/w2 - B2*vdv + vB*dvB;
    for (int j = 0; j < 3; ++j) {
      const double S = (fluid_energy + B2)*v[j] - vB*B[j];
      du[j] = (d_fluid_energy + 2.0*BdB)*v[j] + (fluid_energy + B2)*dv[j]
            - dvB*B[j] - vB*dB[j];
      df[j] = du[j]*v[0] + S*dv[0]
            - B[0]*(dB[j]/w2 - 2.0*B[j]*vdv + dvB*v[j] + vB*dv[j]);
    }
    df[0] += d_pt;
    for (int j = 1; j < 3; ++j) {
      du[j+2] = dB[j];
      df[j+2] = dv[0]*B[j] + v[0]*dB[j] - B[0]*dv[j];
    }
    du[5] = w*drho + D*w2*vdv;
    df[5] = du[5]*v[0] + D*dv[0];
    du[6] = w*w2*v2/(w + 1.0)*drho + (h_gamma*w2 - 1.0)*dp
          + (2.0*fluid_energy - D)*w2*vdv
          + (1.0 + v2)*BdB + B2*vdv - vB*dvB;
    df[6] = du[0] - df[5];
  }

  #pragma acc routine seq
  bool factor()
  {
    for (int k = 0; k < 7; ++k) {
      double du[7], df[7];
      derivatives(k, du, df);
      const double column_scale = k == 3 || k == 4 ? scale[3] : 1.0;
      for (int j = 0; j < 7; ++j) {
        lu[j][k] = du[j]*(column_scale/scale[j]);
        flux[j][k] = df[j]*(column_scale/scale[j]);
      }
    }
    for (int k = 0; k < 7; ++k) {
      int row = k;
      for (int j = k+1; j < 7; ++j) {
        if (fabs(lu[j][k]) > fabs(lu[row][k])) row = j;
      }
      if (!(fabs(lu[row][k]) > 1.e-13) || !std::isfinite(lu[row][k])) return false;
      pivot[k] = row;
      for (int j = 0; j < 7; ++j) {
        const double tmp = lu[k][j];
        lu[k][j] = lu[row][j];
        lu[row][j] = tmp;
      }
      for (int j = k+1; j < 7; ++j) {
        lu[j][k] /= lu[k][k];
        for (int m = k+1; m < 7; ++m) lu[j][m] -= lu[j][k]*lu[k][m];
      }
    }
    return true;
  }

  #pragma acc routine seq
  void apply_shifted(double speed, const double *input, double *output) const
  {
    double primitive[7];
    for (int j = 0; j < 7; ++j) primitive[j] = input[j];
    for (int k = 0; k < 7; ++k) {
      const double value = primitive[pivot[k]];
      primitive[pivot[k]] = primitive[k];
      primitive[k] = value;
    }
    for (int j = 0; j < 7; ++j) {
      for (int k = 0; k < j; ++k) primitive[j] -= lu[j][k]*primitive[k];
    }
    for (int j = 6; j >= 0; --j) {
      for (int k = j+1; k < 7; ++k) primitive[j] -= lu[j][k]*primitive[k];
      primitive[j] /= lu[j][j];
    }
    for (int j = 0; j < 7; ++j) {
      output[j] = -speed*input[j];
      for (int k = 0; k < 7; ++k) output[j] += flux[j][k]*primitive[k];
    }
  }
};

// Eliminate primitive perturbations using Z = rho h W^2. The inverse
// of the momentum block is (I + B B^T/Z)/(Z + B^2).
struct AnalyticJacobian : FaceJacobian {
  double invZ, inv_inertia, inv_g, inv_wg, D, v2;
  double pressure_velocity, inv_denominator;
  double inv_w2, inv_rho, inv_energy_scale, inv_field_scale;
  double velocity_response[3], energy_response[3], momentum[3];

  #pragma acc routine seq
  bool prepare()
  {
    const double Z = rho_h*w2;
    inv_w2 = 1.0/w2;
    inv_rho = 1.0/rho;
    inv_energy_scale = 1.0/scale[6];
    inv_field_scale = 1.0/scale[3];
    if (!std::isfinite(inv_rho) || !std::isfinite(inv_energy_scale) ||
        !std::isfinite(inv_field_scale)) return false;
    invZ = 1.0/Z;
    inv_inertia = 1.0/(Z+B2);
    inv_g = (gamma-1.0)/gamma;
    inv_wg = inv_g/sqrt(w2);
    D = rho*sqrt(w2);
    v2 = v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
    pressure_velocity = (2.0*Z-rho*w2)*inv_g;
    double denominator = 1.0-inv_g/w2;
    double scale_sum = 1.0;
    for (int j=0; j<3; ++j) {
      velocity_response[j] = (v[j]+B[j]*vB*invZ)*inv_inertia;
      energy_response[j] = (B2+pressure_velocity)*v[j]-vB*B[j];
      momentum[j] = (Z+B2)*v[j]-vB*B[j];
      const double term = energy_response[j]*velocity_response[j];
      denominator -= term;
      scale_sum += fabs(term);
    }
    // Bound amplification from the momentum block, Lorentz factors and
    // cancellation in the scalar energy equation before using its inverse.
    if (!(denominator > 1.e-3*scale_sum*w2*(1.0+B2*invZ)) ||
        !std::isfinite(denominator)) return false;
    inv_denominator = 1.0/denominator;
    return true;
  }

  #pragma acc routine seq
  void apply_shifted(double speed, const double *input, double *output) const
  {
    const double dB[3] = {0.0,input[3]*scale[3],input[4]*scale[4]};
    const double B_dB = B[1]*dB[1]+B[2]*dB[2];
    const double v_dB = v[1]*dB[1]+v[2]*dB[2];
    const double dD = input[5]*rho;
    double dv[3], B_rhs = 0.0;
    for (int j=0; j<3; ++j) {
      dv[j] = input[j]*scale[j]-2.0*B_dB*v[j]+B[j]*v_dB+vB*dB[j];
      B_rhs += B[j]*dv[j];
    }
    double dZ = input[6]*scale[6]+(1.0-inv_wg)*dD-(1.0+v2)*B_dB+vB*v_dB;
    for (int j=0; j<3; ++j) {
      dv[j] = (dv[j]+B[j]*(B_rhs*invZ))*inv_inertia;
      dZ -= energy_response[j]*dv[j];
    }
    dZ *= inv_denominator;
    double v_dv = 0.0, d_vB = v_dB;
    for (int j=0; j<3; ++j) {
      dv[j] -= velocity_response[j]*dZ;
      v_dv += v[j]*dv[j];
      d_vB += B[j]*dv[j];
    }
    const double dp = inv_g*dZ*inv_w2-pressure_velocity*v_dv-inv_wg*dD;
    const double dpt = dp+B_dB*inv_w2-B2*v_dv+vB*d_vB;
    for (int j=0; j<3; ++j) {
      const double stress = dB[j]*inv_w2-2.0*B[j]*v_dv+d_vB*v[j]+vB*dv[j];
      output[j] = (v[0]-speed)*input[j]+(momentum[j]*dv[0]-B[0]*stress)*inv_energy_scale;
    }
    output[0] += dpt*inv_energy_scale;
    for (int j=1; j<3; ++j)
      output[j+2] = (v[0]-speed)*input[j+2]+(B[j]*dv[0]-B[0]*dv[j])*inv_field_scale;
    const double mass_flux = v[0]*dD+D*dv[0];
    output[5] = mass_flux*inv_rho-speed*input[5];
    output[6] = input[0]-mass_flux*inv_energy_scale-speed*input[6];
  }
};

// Magnetosonic quartic (Teukolsky Eq. 2.30) in offset x = lambda - vn.
// The entropy and Alfvén speeds bracket the four roots in increasing order.
struct MagnetosonicQuartic {
  double vn, fluid, magnetic, sound, bn, vB;
  bool zero_bn;

  #pragma acc routine seq
  double value(double x, double *derivative = nullptr) const
  {
    const double speed = vn + x;
    const double light_gap = (1.0 - speed)*(1.0 + speed);
    const double x2 = x*x;
    if (zero_bn) {
      const double magnetic_term = magnetic - sound*vB*vB;
      if (derivative) *derivative = 2.0*(fluid*x + magnetic_term*speed);
      return fluid*x2 - magnetic_term*light_gap;
    }
    const double bx = bn - vB*x;
    const double term = fluid*x2 - magnetic*light_gap;
    const double sound_bx = sound*bx;
    if (derivative) {
      *derivative = 2.0*(x*(term + (fluid*x + magnetic*speed)*x)
                       - sound_bx*(vB*light_gap + bx*speed));
    }
    return term*x2 + sound_bx*bx*light_gap;
  }

  #pragma acc routine seq
  bool encloses_slow_root(double x, double lo, double hi, bool increasing) const
  {
    if (!(lo <= x && x <= hi)) return false;
    const double radius = 8.e-16*(1.0 + fabs(x));
    const double flo = value(fmax(lo, x - radius));
    const double fhi = value(fmin(hi, x + radius));
    return increasing ? flo < 0.0 && fhi > 0.0 : flo > 0.0 && fhi < 0.0;
  }

  #pragma acc routine seq
  bool slow_pair(double fast_left, double fast_right, double alfven_left,
                 double alfven_right, double &slow_left, double &slow_right) const
  {
    // In x = lambda - vn the constant and linear coefficients determine
    // the product and sum of the slow pair once both fast roots are known.
    const double fm = fast_left - vn, fp = fast_right - vn;
    const double leading = (fluid + magnetic - sound*vB*vB)*fm*fp;
    if (!(leading < 0.0)) return false;
    const double gap = (1.0 - vn)*(1.0 + vn);
    const double product = sound*bn*bn*gap/leading;
    if (!(product < 0.0)) return false;
    const double sum = 2.0*sound*bn*(vB*gap + bn*vn)/leading
                     - product*(1.0/fm + 1.0/fp);
    const double big = 0.5*(sum + copysign(sqrt(sum*sum - 4.0*product), sum));
    if (!std::isfinite(big) || big == 0.0) return false;
    const double small = product/big;
    const double xm = fmin(big, small), xp = fmax(big, small);
    if (!encloses_slow_root(xm, alfven_left, 0.0, true) ||
        !encloses_slow_root(xp, 0.0, alfven_right, false)) return false;
    slow_left = vn + xm;
    slow_right = vn + xp;
    return true;
  }

  #pragma acc routine seq
  double root(double lo, double hi, bool left_positive, double seed) const
  {
    // Use Newton steps while they stay inside the characteristic bracket.
    // Check a small enclosing interval before accepting a converged iterate.
    double x = seed > lo && seed < hi ? seed : lo + 0.5*(hi - lo);
    for (int step = 0; step < 12; ++step) {
      if (x == lo || x == hi) break;
      double derivative;
      const double f = value(x, &derivative);
      const double next = x - f/derivative;
      if ((f > 0.0) == left_positive) lo = x;
      else hi = x;
      const double tolerance = 4.0e-16*(1.0 + fabs(x));
      if (fabs(next - x) <= tolerance) {
        const double check_lo = fmax(lo, next - 2.0*tolerance);
        const double check_hi = fmin(hi, next + 2.0*tolerance);
        if (check_lo < check_hi &&
            ((check_lo == lo || (value(check_lo) > 0.0) == left_positive) &&
             (check_hi == hi || (value(check_hi) > 0.0) != left_positive))) {
          return vn + check_lo + 0.5*(check_hi - check_lo);
        }
      }
      x = next > lo && next < hi ? next : lo + 0.5*(hi - lo);
    }
    for (int step = 0; step < 53; ++step) {
      const double mid = lo + 0.5*(hi - lo);
      if (mid == lo || mid == hi) break;
      if ((value(mid) > 0.0) == left_positive) lo = mid;
      else hi = mid;
    }
    return vn + lo + 0.5*(hi - lo);
  }
};

#pragma acc routine seq
inline bool wave_speeds(const FaceJacobian &face, double *speed, double left, double right)
{
  const double vn = face.v[0];
  const double inv_w2 = 1.0/face.w2;
  const double cs2 = face.gamma*face.p/face.rho_h;
  const double sqrt_h = sqrt(face.total_h);
  const double bn = face.B[0]*inv_w2;
  const double alfven_product = face.rho_h + face.B2*inv_w2;
  if (!(cs2 > 0.0 && cs2 < 1.0 && sqrt_h > 0.0)) return false;
  // Rationalize the cancelling denominator and order the pair even for Bn < 0.
  const double plus = face.vB >= 0.0 ? sqrt_h + face.vB : alfven_product/(sqrt_h - face.vB);
  const double minus = face.vB <= 0.0 ? sqrt_h - face.vB : alfven_product/(sqrt_h + face.vB);
  const double alfven_left = fmin(bn/plus, -bn/minus);
  const double alfven_right = fmax(bn/plus, -bn/minus);
  if (!(alfven_left >= -1.0 - vn && alfven_right <= 1.0 - vn)) return false;
  const MagnetosonicQuartic poly{vn, face.rho_h/face.total_h*(1.0 - cs2),
    inv_w2*(1.0 - face.rho_h/face.total_h*(1.0 - cs2)),
    inv_w2*cs2/face.total_h, bn, face.vB, bn == 0.0};
  speed[1] = vn + alfven_left;
  speed[3] = vn;
  speed[5] = vn + alfven_right;
  // The HLL fan edges seed the fast roots of the mean-state quartic.
  speed[0] = poly.root(-1.0 - vn, alfven_left, true, left - vn);
  speed[6] = poly.root(alfven_right, 1.0 - vn, false, right - vn);
  if (bn != 0.0 && poly.slow_pair(speed[0], speed[6], alfven_left, alfven_right,
                                  speed[2], speed[4])) return true;
  speed[2] = bn == 0.0 ? vn : poly.root(alfven_left, 0.0, false, 0.5*alfven_left);
  speed[4] = bn == 0.0 ? vn : poly.root(0.0, alfven_right, true, 0.5*alfven_right);
  return true;
}

#pragma acc routine seq
inline int fan_segment(double speed, double left, double right)
{
  if (speed <= left) return 0;
  if (speed < 0.0) return 1;
  if (speed < right) return 2;
  return 3;
}

#pragma acc routine seq
template<class Jacobian>
inline bool apply_polynomial(const Jacobian &face, const double *jump, const double *speed,
                             const double *coeff, int count, double *result)
{
  double scaled_jump[7], work[7];
  for (int j = 0; j < 7; ++j) {
    scaled_jump[j] = jump[j]/face.scale[j];
    work[j] = coeff[count-1]*scaled_jump[j];
  }
  for (int k = count-2; k >= 0; --k) {
    double shifted[7];
    face.apply_shifted(speed[k], work, shifted);
    for (int j = 0; j < 7; ++j) work[j] = shifted[j] + coeff[k]*scaled_jump[j];
  }
  for (int j=0; j<7; ++j) {
    work[j] *= face.scale[j];
    if (!std::isfinite(work[j])) return false;
  }
  for (int j=0; j<7; ++j) result[j] = work[j];
  return true;
}

// Newton interpolation of the HLLEM correction as a function of wave speed.
// Applying this polynomial to the Jacobian sums all seven spectral projectors.
// Coincident speeds have one correction on their entire eigenspace.
#pragma acc routine seq
inline bool spectral_correction(FaceJacobian &face, double left, double right,
                                const double *jump, double *result)
{
  double speed[7];
  if (!wave_speeds(face, speed, left, right)) return false;
  const double prefactor = -left*right/(right - left);
  const double slope[4] = {0.0, -prefactor/left, -prefactor/right, 0.0};
  double coeff[7];
  int segment[7], count = 0;
  for (int j = 0; j < 7; ++j) {
    if (!std::isfinite(speed[j])) return false;
    if (count > 0 && speed[j] - speed[count-1] <= 8.e-15) continue;
    const double s = speed[j];
    speed[count] = s;
    segment[count] = fan_segment(s, left, right);
    coeff[count] = s < 0.0 ? fmax(0.0, (s-left)*slope[1])
                           : fmax(0.0, (s-right)*slope[2]);
    ++count;
  }
  for (int degree = 1; degree < count; ++degree) {
    for (int j = count-1; j >= degree; --j) {
      const int start = j-degree;
      if (segment[start] == segment[j]) {
        coeff[j] = degree == 1 ? slope[segment[j]] : 0.0;
      } else {
        coeff[j] = (coeff[j] - coeff[j-1])/(speed[j] - speed[start]);
      }
    }
  }
  // Reject loss of significance in polynomial evaluation near a kink in
  // the dissipation function. The exact polynomial must reproduce every node.
  for (int j = 0; j < count; ++j) {
    double reconstructed = coeff[count-1];
    for (int k = count-2; k >= 0; --k) {
      reconstructed = reconstructed*(speed[j] - speed[k]) + coeff[k];
    }
    const double s = speed[j];
    const double expected = s < 0.0 ? fmax(0.0, (s-left)*slope[1])
                                    : fmax(0.0, (s-right)*slope[2]);
    if (!(fabs(reconstructed - expected) <= 1.e-9*prefactor)) return false;
  }
  AnalyticJacobian analytic{face};
  if (analytic.prepare() && apply_polynomial(analytic,jump,speed,coeff,count,result)) return true;
  DenseJacobian dense{face};
  return dense.factor() && apply_polynomial(dense,jump,speed,coeff,count,result);
}

#pragma acc routine seq
inline bool add_wave(double speed, double left, double right,
                     const double *r, const double *l, const double *jump,
                     double *correction)
{
  double norm = 0.0, scale = 0.0, amplitude = 0.0;
  for (int n = 0; n < 7; ++n) {
    norm += l[n]*r[n];
    scale += fabs(l[n]*r[n]);
    amplitude += l[n]*jump[n];
  }
  if (!std::isfinite(speed) || !(fabs(norm) > 1.e-12*scale)) return false;
  if (speed <= left || speed >= right) return true;
  const double weight = 1.0 - (speed < 0.0 ? speed/left : speed/right);
  const double factor = -(left*right/(right - left))*weight*(amplitude/norm);
  for (int n = 0; n < 7; ++n) correction[n] += factor*r[n];
  return true;
}

// Teukolsky, PRD 113, 124016 (2026), Eqs. (2.74), (2.79), (3.38)
// and (3.41), restricted to dBn = 0. Basis: (Sn, St, Sb, Bt, Bb, D, tau).
#pragma acc routine seq
template<int dir>
bool correction(const double *vl, const double *vr, const double *ul,
                       const double *ur, double gamma, double left,
                       double right, double *result)
{
  GEN_INDEX_CYCLE (dir, VX1, VXn, VXt, VXb);
  GEN_INDEX_CYCLE (dir, BX1, BXn, BXt, BXb);
  GEN_INDEX_CYCLE (dir, MX1, MXn, MXt, MXb);
  if (vl[BXn] != vr[BXn]) return false;
  // Every wave strength vanishes for an exactly zero conserved jump.
  if (ul[RHO] == ur[RHO] && ul[ENG] == ur[ENG] &&
      ul[MXn] == ur[MXn] && ul[MXt] == ur[MXt] && ul[MXb] == ur[MXb] &&
      ul[BXt] == ur[BXt] && ul[BXb] == ur[BXb]) return true;

  // Primitive arithmetic mean. The physical velocity ball is convex.
  const double rho = 0.5*vl[RHO] + 0.5*vr[RHO];
  const double p = 0.5*vl[PRS] + 0.5*vr[PRS];
  const double vn = 0.5*vl[VXn] + 0.5*vr[VXn];
  const double vt = 0.5*vl[VXt] + 0.5*vr[VXt];
  const double vb = 0.5*vl[VXb] + 0.5*vr[VXb];
  const double Bn = vl[BXn];
  const double Bt = 0.5*vl[BXt] + 0.5*vr[BXt];
  const double Bb = 0.5*vl[BXb] + 0.5*vr[BXb];
  const double inv_w2 = 1.0 - (vn*vn + vt*vt + vb*vb);
  if (!(rho > 0.0 && p > 0.0 && inv_w2 > 0.0)) return false;

  const double w2 = 1.0/inv_w2;
  const double w = sqrt(w2);
  const double gamma_ratio = gamma/(gamma - 1.0);
  const double thermal_h = gamma_ratio*(p/rho);
  const double rho_h = rho + gamma_ratio*p;
  const double vB = Bn*vn + Bt*vt + Bb*vb;
  const double B2 = Bn*Bn + Bt*Bt + Bb*Bb;
  const double total_h = rho_h + B2*inv_w2 + vB*vB;
  const int index[7] = {MXn, MXt, MXb, BXt, BXb, RHO, ENG};
  double jump[7], delta[7] = {};
  for (int n = 0; n < 7; ++n) jump[n] = ur[index[n]] - ul[index[n]];
  // Work in reduced energy even for a full-energy build.
  #if RMHD_REDUCED_ENERGY != YES
  jump[6] -= jump[5];
  #endif

  const double sqrt_total_h = sqrt(total_h);
  FaceJacobian face{{vn, vt, vb}, {Bn, Bt, Bb}, rho, p, gamma, w2, vB, B2,
                    rho_h, total_h,
                    {total_h, total_h, total_h, sqrt_total_h, sqrt_total_h,
                     rho, total_h}};
  if (!spectral_correction(face, left, right, jump, delta)) {
    // Ill-conditioned eigensystems retain the entropy and any resolved Alfvén waves.
    const double w_minus_one = w2*(vn*vn + vt*vt + vb*vb)/(w + 1.0);
    const double entropy_r[7] = {w*vn, w*vt, w*vb, 0.0, 0.0, 1.0, w_minus_one};
    const double entropy_l[7] = {w*vn, w*vt, w*vb,
                               Bt/w + w*vB*vt, Bb/w + w*vB*vb,
                               thermal_h - w_minus_one, -w};
    // The entropy normalization simplifies to h - 1. Evaluate it without
    // subtracting two rest-mass terms.
    if (vn > left && vn < right) {
      double amplitude = 0.0;
      for (int n = 0; n < 7; ++n) amplitude += entropy_l[n]*jump[n];
      const double weight = 1.0 - (vn < 0.0 ? vn/left : vn/right);
      const double factor = -(left*right/(right - left))*weight*amplitude/thermal_h;
      for (int n = 0; n < 7; ++n) delta[n] = factor*entropy_r[n];
    }

    // At Type I degeneracy the slow and Alfvén waves share the contact speed.
    // Keep the entropy wave and let HLL handle that degenerate magnetic space.
    if (fabs(Bn) > 1.e-12*sqrt_total_h) {
      const double B21 = Bb*vt - Bt*vb;
      const double B31 = Bn*vt - Bt*vn;
      const double B32 = Bn*vb - Bb*vn;
      for (int sign = -1; sign <= 1; sign += 2) {
        const double alfven_h = sign*sqrt_total_h;
        // Rationalize the cancelling branch of v.B +/- sqrt(total_h).
        const double r1 = alfven_h*vB >= 0.0 ? vB + alfven_h
                           : (rho_h + B2*inv_w2)/(alfven_h - vB);
        const double speed = vn + Bn*inv_w2/r1;
        const double pol_t = Bb + B32*speed;
        const double pol_b = Bt + B31*speed;
        // Type II degeneracy: an individual Alfvén polarization is undefined.
        if (hypot(pol_t, pol_b) <= 1.e-12*sqrt(B2)) continue;
        const double r4 = B2 + r1*vB*w2;
        const double r[7] = {
          -2.0*alfven_h*B21*(Bn + r1*vn*w2),
          -alfven_h*(Bn*B32 + Bt*B21 + r1*w2*(Bb + vt*B21 + vn*B32)),
           alfven_h*(Bn*B31 - Bb*B21 + r1*w2*(Bt - vb*B21 + vn*B31)),
           alfven_h*Bb + vb*r4,
          -alfven_h*Bt - vt*r4,
          -rho*w*B21,
          -B21*w*(2.0*w*alfven_h*r1 - rho)
        };
        const double l[7] = {B21*speed, pol_t, -pol_b,
                             -pol_t*alfven_h, pol_b*alfven_h,
                             -B21, -B21};
        if (!add_wave(speed, left, right, r, l, jump, delta)) return false;
      }
    }
  }
  #if RMHD_REDUCED_ENERGY != YES
  delta[6] += delta[5];
  #endif
  for (int n = 0; n < 7; ++n) {
    if (!std::isfinite(delta[n]) || !std::isfinite(result[index[n]] + delta[n])) {
      return false;
    }
  }
  for (int n = 0; n < 7; ++n) result[index[n]] += delta[n];
  return true;
}

template bool correction<IDIR>(const double *, const double *, const double *,
                               const double *, double, double, double, double *);
template bool correction<JDIR>(const double *, const double *, const double *,
                               const double *, double, double, double, double *);
template bool correction<KDIR>(const double *, const double *, const double *,
                               const double *, double, double, double, double *);

#pragma omp end declare target
} // namespace RMHD_HLLEM
#endif
