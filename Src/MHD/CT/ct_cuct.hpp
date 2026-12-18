#pragma once
// Minoshima, Miyoshi & Matsumoto (2019), Eqs. 38-42, second-order
// Cartesian FV adaptation. CT_Store_Arith already stores signed, final
// magnetic fluxes (including any FOFC replacement) in emf->e.
namespace cuct {
template<int A, int B>
inline double edge(const Data *d,const Grid *g,int i,int j,int k) {
  constexpr int C=3-A-B;
  const auto &v=d->Vc;
  const auto &s=d->Vs;
  const auto &e=d->emf->e[C];
  constexpr int ax=A==0,ay=A==1,az=A==2,bx=B==0,by=B==1,bz=B==2;
  const int ia=i-ax,ja=j-ay,ka=k-az,ib=i-bx,jb=j-by,kb=k-bz;
  const int ix=ia-bx,jy=ja-by,kz=ka-bz;
  const int m=A==0?i:(A==1?j:k),n=B==0?i:(B==1?j:k);
  // Linear interpolation to the common edge, also on stretched meshes.
  const double wa=g->dx[A][m]/(g->dx[A][m-1]+g->dx[A][m]);
  const double wb=g->dx[B][n]/(g->dx[B][n-1]+g->dx[B][n]);
  auto a=[&](double l,double r){return wa*l+(1.-wa)*r;};
  auto b=[&](double l,double r){return wb*l+(1.-wb)*r;};
  auto mean=[&](int t){return b(a(v(ix,jy,kz,t),v(ib,jb,kb,t)),
                               a(v(ia,ja,ka,t),v(i,j,k,t)));};
  auto ca=[&](int x,int y,int z){
    auto f=[&](int l,int h,int p){
      return s[A](x,y,z)*v(l,h,p,VX1+B)-v(l,h,p,VX1+A)*v(l,h,p,BX1+B);
    };
    return a(f(x-ax,y-ay,z-az),f(x,y,z));
  };
  auto cb=[&](int x,int y,int z){
    auto f=[&](int l,int h,int p){
      return v(l,h,p,VX1+B)*v(l,h,p,BX1+A)-s[B](x,y,z)*v(l,h,p,VX1+A);
    };
    return b(f(x-bx,y-by,z-bz),f(x,y,z));
  };
  const double centralA=b(ca(ib,jb,kb),ca(i,j,k));
  const double centralB=a(cb(ia,ja,ka),cb(i,j,k));
  const double fullA=b(e[A](ib,jb,kb),e[A](i,j,k));
  const double fullB=a(e[B](ia,ja,ka),e[B](i,j,k));
#if GPLUTO_CUCT_KIND == 2
  const double theta=.5;
#else
  const double rho=mean(RHO);
#if PHYSICS == MHD || GPLUTO_CUCT_KIND == 3
  const double inv=1./sqrt(rho);
  auto speed=[&](int t){return fabs(mean(VX1+t))+fabs(mean(BX1+t))*inv;};
#else
  // Spectral radius of the two lab-frame RMHD Alfven characteristics.
  // lambda_i = v_i +/- (1-v^2) B_i / (sqrt(w+b^2) +/- v.B).
  double vel[3],mag[3],ig=1.,bb=0.,vb=0.;
  for(int t=0;t<3;t++){
    vel[t]=mean(VX1+t);mag[t]=mean(BX1+t);
    ig-=vel[t]*vel[t];bb+=mag[t]*mag[t];vb+=vel[t]*mag[t];
  }
  const double gamma=d->run_config->gamma;
  const double w=rho+gamma/(gamma-1.)*mean(PRS);
  const double h=sqrt(w+ig*bb+vb*vb);
  const double u=ig/(h+vb),l=ig/(h-vb);
  auto speed=[&](int t){return fmax(fabs(vel[t]+mag[t]*u),fabs(vel[t]-mag[t]*l));};
#endif
  const double sa=speed(A)+1.e-6,sb=speed(B)+1.e-6;
  const double theta=sa/(sa+sb);
#endif
  // Average only the central terms. Both upwind corrections enter in full.
  return (1.-theta)*centralA+theta*centralB+(fullA-centralA)+(fullB-centralB);
}

inline void compute(const Data *d,const Grid *g,const RBox *box) {
  for(int k=box->kbeg;k<=box->kend+1;k++)
  for(int j=box->jbeg;j<=box->jend+1;j++)
  for(int i=box->ibeg;i<=box->iend+1;i++){
    if(i<=box->iend)d->emf->Ee[0](i,j,k)=edge<1,2>(d,g,i,j,k);
    if(j<=box->jend)d->emf->Ee[1](i,j,k)=edge<2,0>(d,g,i,j,k);
    if(k<=box->kend)d->emf->Ee[2](i,j,k)=edge<0,1>(d,g,i,j,k);
  }
}
}
