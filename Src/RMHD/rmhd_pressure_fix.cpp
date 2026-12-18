////////////////////////////////////////////////////////////////////////
/*!
  \file
  \brief Fixed-pressure RMHD inversion using the inverse Lorentz factor.

  Adapted from the gPLUTO RMHD pressure fix by A. Mignone and C. Zanni.
  Holding D, momentum and B fixed, solve for inverse Lorentz factor to
  avoid loss of energy accuracy when the velocity approaches light speed.
*/
////////////////////////////////////////////////////////////////////////
#include "gpluto.hpp"
#include <cmath>
#include <limits>

uint32_t RMHD_PressureFix(double *u, double *v, RunConfig &rc)
{
#if defined(_OPENACC) || defined(_OPENMP)
  using Real = double;
#else
  using Real = long double;
#endif
  const Real D=u[RHO], p=rc.small_prs;
  if (!(D>0 && p>0)) return ERR_PRESSURE_FIX;
#if EOS == IDEAL
  const Real gamma=rc.gamma;
  if (!(gamma>1)) return ERR_PRESSURE_FIX;
  const Real a=p*gamma/(gamma-1);
#endif
  const Real bx=u[BX1], by=u[BX2], bz=u[BX3];
  const Real mx=u[MX1], my=u[MX2], mz=u[MX3];
  const Real bb=bx*bx+by*by+bz*bz, mb=mx*bx+my*by+mz*bz;
  const Real mm=mx*mx+my*my+mz*mz;

  // x=1/Lorentz. For an ideal gas W=D/x+a/x^2. Both components of velocity (parallel
  // and transverse to B) increase in magnitude as W decreases. Thus
  // f=x^2+v^2-1 has a unique zero on (0,1], with f(0)=-1.
  Real lo=0, hi=1;
  for(int iter=0;iter<100;++iter){
    const Real x=(lo+hi)/2;
#if EOS == IDEAL
    const Real W=(D*x+a)/(x*x);
#elif EOS == TAUB
    const Real W=(Real(2.5)*p+std::sqrt(Real(2.25)*p*p+D*D*x*x))/(x*x);
#endif
    const Real s=mb/W, h=W+bb;
    const Real vv=(mm+s*s*(2*W+bb))/(h*h);
    const Real f=(vv-1)+x*x;
    if (!std::isfinite(f) || !std::isfinite(W)) return ERR_PRESSURE_FIX;
    if (x==lo || x==hi || f==0) {
      if (std::abs(f)>128*std::numeric_limits<Real>::epsilon())
        return ERR_PRESSURE_FIX;
      const double vx=(mx+s*bx)/h, vy=(my+s*by)/h, vz=(mz+s*bz)/h;
      if (!(vx*vx+vy*vy+vz*vz<1.0)) return ERR_PRESSURE_FIX;
      Real E=W-p+((1+vv)*bb-s*s)/2;
#if RMHD_REDUCED_ENERGY == YES
      E-=D;
#endif
      if (!std::isfinite(double(E)) || !(double(D*x)>0.)) return ERR_PRESSURE_FIX;
      v[RHO]=D*x;
      v[PRS]=p;
      v[VX1]=vx;
      v[VX2]=vy;
      v[VX3]=vz;
      u[ENG]=E;
#if ENTROPY_SWITCH
      u[ENTR]=v[RHO]*Entropy(v,rc);
#endif
      return 0;
    }
    if (f>0) hi=x;
    else lo=x;
  }
  return ERR_PRESSURE_FIX;
}
