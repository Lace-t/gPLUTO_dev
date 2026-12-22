////////////////////////////////////////////////////////////////////////
/*!
  \file
  \brief  Collects different EMF averaging schemes.

  \author  A. Mignone   (andrea.mignone@unito.it)\n
           M. Rossazza  (marco.rossazza@unito.it)
  \date    Nov 17, 2025
*/
////////////////////////////////////////////////////////////////////////
#include "gpluto.hpp"
#ifdef CT_AXIAL_DIR
#include <algorithm>
#include <limits>
#include <vector>
#if CT_EMF_AVERAGE == UCT_HLL
namespace {
template<int T>
inline void reconstruct_hll_edge(const Data *, const Grid *, int, int, int,
                                 double, double, double &, double &);
}
#endif
#endif

////////////////////////////////////////////////////////////////////////
/*!
  Compute arithmetic average of EMF at cell edges by combining
  the four electric field values computed at zone faces
  as upwind Godunov fluxes into an edge-centered value.\n
  The face-centered EMF should have been stored by previous calls
  to CT_StoreEMF() during the one-dimensional sweeps.\n
  This function employs a simple arithmetic averaging of the
  face-centered electric field.
  
  \b References:
  - "A Staggered Mesh Algorithm Using High Order Godunov Fluxes to
  Ensure Solenoidal Magnetic Fields in Magnetohydrodynamic
  Simulations"\n
  Balsara \& Spicer, JCP (1999) 149, 270.
  
  \param [in]      Z1    pointer to EMF structure
  \param [in]      w     weighting factor
  \param [in]  Grid     w     weighting factor
  
  \return  This function has no return value.
*/
////////////////////////////////////////////////////////////////////////
void CT_EMF_ArithmeticAverage (const EMF *Z1, const double w, RBox *box)
{
#if DIMENSIONS > 1

  int i, j, k;
  int di = 0, dj = 0, dk = 0;  // Extension zones for HIGH_ORDER 
  int ibeg = box->ibeg, iend = box->iend;
  int jbeg = box->jbeg, jend = box->jend;
  int kbeg = box->kbeg, kend = box->kend;
  #ifdef HIGH_ORDER 
  di = INCLUDE_IDIR;
  dj = INCLUDE_JDIR;
  dk = INCLUDE_KDIR;
  #endif

  #if CT_ENERGY_CORRECTION > 1
  QuitPLUTO("Conservative CT energy correction unavailable for Arithmetic EMF ",1);
  #endif

  mynvtxstart_("CT_EMF_ArithmeticAverage",YELLOW);

  #if INCLUDE_JDIR && INCLUDE_KDIR
  auto &Ex1e = Z1->Ee[IDIR];
  #pragma omp target teams distribute parallel for collapse(3) 
  #pragma acc parallel loop collapse(3)
  for (k = kbeg;    k <= kend+1;  k++){
  for (j = jbeg;    j <= jend+1;  j++){
  for (i = ibeg-di; i <= iend+di; i++){
    Ex1e(i,j,k) = w*(  Z1->e[IDIR][KDIR](i,j,k) + Z1->e[IDIR][KDIR](i,j-1,k)
                     + Z1->e[IDIR][JDIR](i,j,k) + Z1->e[IDIR][JDIR](i,j,k-1));
  }}}
  #endif

  #if INCLUDE_IDIR && INCLUDE_KDIR
  auto &Ex2e = Z1->Ee[JDIR];
  #pragma omp target teams distribute parallel for collapse(3)
  #pragma acc parallel loop collapse(3)
  for (k = kbeg;    k <= kend+1;  k++){
  for (j = jbeg-dj; j <= jend+dj; j++){
  for (i = ibeg;    i <= iend+1;  i++){
    Ex2e(i,j,k) = w*(  Z1->e[JDIR][IDIR](i,j,k) + Z1->e[JDIR][IDIR](i,j,k-1)
                     + Z1->e[JDIR][KDIR](i,j,k) + Z1->e[JDIR][KDIR](i-1,j,k));
  }}}
  #endif

  #if INCLUDE_IDIR && INCLUDE_JDIR
  auto &Ex3e = Z1->Ee[KDIR];
  #pragma omp target teams distribute parallel for collapse(3)
  #pragma acc parallel loop collapse(3)
  for (k = kbeg-dk; k <= kend+dk; k++){
  for (j = jbeg;    j <= jend+1;  j++){
  for (i = ibeg;    i <= iend+1;  i++){
    Ex3e(i,j,k) = w*(  Z1->e[KDIR][IDIR](i,j,k) + Z1->e[KDIR][IDIR](i,j-1,k)
                     + Z1->e[KDIR][JDIR](i,j,k) + Z1->e[KDIR][JDIR](i-1,j,k));
  }}}
  #endif
  
  mynvtxstop_();

#endif
}

////////////////////////////////////////////////////////////////////////
/*!
  Add derivatives to the 4-point arithmetic average of magnetic fields.
  Obtain the electric field at corners.
  
  \b References:
  - "An unsplit Godunov method for ideal MHD via constrained transport"\n
  Gardiner & Stone, JCP (2005) 205, 509.
  See Eq. (41), (45) and (50).
  
  \param [in]      d     pointer to PLUTO Data structure
  \param [in]      emf   pointer to EMF structure
  \param [in]      grid  pointer to Grid structure
  
  \return  This function has no return value.
*/
////////////////////////////////////////////////////////////////////////
void CT_EMF_IntegrateToCorner (const Data *data, const EMF *emf, RBox *box)

#define DEX_DYP(k,j,i) (emf->e[IDIR][JDIR](i,j+1,k) - data->Ex1(i,j,k))
#define DEX_DZP(k,j,i) (emf->e[IDIR][KDIR](i,j,k+1) - data->Ex1(i,j,k))

#define DEY_DXP(k,j,i) (emf->e[JDIR][IDIR](i+1,j,k) - data->Ex2(i,j,k))
#define DEY_DZP(k,j,i) (emf->e[JDIR][KDIR](i,j,k+1) - data->Ex2(i,j,k))

#define DEZ_DXP(k,j,i) (emf->e[KDIR][IDIR](i+1,j,k) - data->Ex3(i,j,k))
#define DEZ_DYP(k,j,i) (emf->e[KDIR][JDIR](i,j+1,k) - data->Ex3(i,j,k))

#define DEX_DYM(k,j,i) (data->Ex1(i,j,k) - emf->e[IDIR][JDIR](i,j,k))
#define DEX_DZM(k,j,i) (data->Ex1(i,j,k) - emf->e[IDIR][KDIR](i,j,k))

#define DEY_DXM(k,j,i) (data->Ex2(i,j,k) - emf->e[JDIR][IDIR](i,j,k))
#define DEY_DZM(k,j,i) (data->Ex2(i,j,k) - emf->e[JDIR][KDIR](i,j,k))

#define DEZ_DXM(k,j,i) (data->Ex3(i,j,k) - emf->e[KDIR][IDIR](i,j,k))
#define DEZ_DYM(k,j,i) (data->Ex3(i,j,k) - emf->e[KDIR][JDIR](i,j,k))
{
#if DIMENSIONS > 1
  int    i, j, k;
  signed char  sx, sy, sz;
  double wS, wN, wE, wW;

  int ibeg = box->ibeg, iend = box->iend;
  int jbeg = box->jbeg, jend = box->jend;
  int kbeg = box->kbeg, kend = box->kend;

  #if CT_ENERGY_CORRECTION > 1
  QuitPLUTO("Conservative CT energy correction unavailable for CT_Contact EMF ",1);
  #endif

  // --------------------------------------------
  // 1. Compute Ex1e
  // --------------------------------------------

  #if INCLUDE_JDIR && INCLUDE_KDIR
  #pragma omp target teams distribute parallel for collapse(3)
  #pragma acc parallel loop collapse(3) present(data, emf)
  for (k = kbeg; k <= kend + INCLUDE_KDIR; k++){
  for (j = jbeg; j <= jend + INCLUDE_JDIR; j++){
  for (i = ibeg; i <= iend; i++){

    // 1a. Span Y - Faces:    dEx/dz
    
    sy = emf->svy(i,j,k-1);
    sy = emf->sv[JDIR](i,j,k-1);

    if   (sy != 0) wS = sy > 0 ? 1.0:0.0;
    else           wS = 0.5;

    sy = emf->svy(i,j,k);
    sy = emf->sv[JDIR](i,j,k);

    if   (sy != 0) wN = sy > 0 ? 1.0:0.0;
    else           wN = 0.5;

    emf->Ee[IDIR](i,j,k)  +=   wS*DEX_DZP(k-1,j-1,i) + (1.0-wS)*DEX_DZP(k-1,j,i)
                             - wN*DEX_DZM(k,j-1,i)   - (1.0-wN)*DEX_DZM(k,j,i);  

    // 1b. Span Z - Faces:    dEx/dy

    sz = emf->svz(i,j-1,k);
    sz = emf->sv[KDIR](i,j-1,k);

    if   (sz != 0) wW = sz > 0 ? 1.0:0.0;
    else           wW = 0.5;

    sz = emf->svz(i,j,k);
    sz = emf->sv[KDIR](i,j,k);

    if   (sz != 0) wE = sz > 0 ? 1.0:0.0;
    else           wE = 0.5;

    emf->Ee[IDIR](i,j,k)  +=   wW*DEX_DYP(k-1,j-1,i) + (1.0-wW)*DEX_DYP(k,j-1,i)
                             - wE*DEX_DYM(k-1,j,i)   - (1.0-wE)*DEX_DYM(k,j,i);

  }}}
  #endif

  // --------------------------------------------
  // 2. Compute Ex2e
  // --------------------------------------------

  #if INCLUDE_IDIR && INCLUDE_KDIR
  #pragma omp target teams distribute parallel for collapse(3)
  #pragma acc parallel loop collapse(3) present(data, emf)
  for (k = kbeg; k <= kend + INCLUDE_KDIR; k++){
  for (j = jbeg; j <= jend; j++){
  for (i = ibeg; i <= iend + INCLUDE_IDIR; i++){

    // 2a. Span Z - Faces:    dEy/dx

    sz = emf->svz(i-1,j,k);
    sz = emf->sv[KDIR](i-1,j,k);
    if   (sz != 0) wS = sz > 0 ? 1.0:0.0;
    else           wS = 0.5;

    sz = emf->svz(i,j,k);
    sz = emf->sv[KDIR](i,j,k);
    if   (sz != 0) wN = sz > 0 ? 1.0:0.0;
    else           wN = 0.5;

    emf->Ee[JDIR](i,j,k)  +=   wS*DEY_DXP(k-1,j,i-1) + (1.0-wS)*DEY_DXP(k,j,i-1)
                             - wN*DEY_DXM(k-1,j,i)   - (1.0-wN)*DEY_DXM(k,j,i);

    // 2b. Span X - Faces:    dEy/dz

    sx = emf->svx(i,j,k-1);
    sx = emf->sv[IDIR](i,j,k-1);

    if   (sx != 0) wW = sx > 0 ? 1.0:0.0;
    else           wW = 0.5;

    sx = emf->svx(i,j,k);
    sx = emf->sv[IDIR](i,j,k);

    if   (sx != 0) wE = sx > 0 ? 1.0:0.0;
    else           wE = 0.5;

    emf->Ee[JDIR](i,j,k)  +=   wW*DEY_DZP(k-1,j,i-1) + (1.0-wW)*DEY_DZP(k-1,j,i)
                             - wE*DEY_DZM(k,j,i-1)   - (1.0-wE)*DEY_DZM(k,j,i);

  }}}
  #endif

  // --------------------------------------------
  // 3. Compute Ex3e
  // --------------------------------------------

  #if INCLUDE_IDIR && INCLUDE_JDIR
  #pragma omp target teams distribute parallel for collapse(3)
  #pragma acc parallel loop collapse(3) present(data, emf)
  for (k = kbeg; k <= kend; k++){
  for (j = jbeg; j <= jend + INCLUDE_JDIR; j++){
  for (i = ibeg; i <= iend + INCLUDE_IDIR; i++){

    // 3a. Span X - Faces:    dEz/dy

    sx = emf->svx(i,j-1,k);
    sx = emf->sv[IDIR](i,j-1,k);

    if   (sx != 0) wS = sx > 0 ? 1.0:0.0;
    else           wS = 0.5;

    sx = emf->svx(i,j,k);
    sx = emf->sv[IDIR](i,j,k);

    if   (sx != 0) wN = sx > 0 ? 1.0:0.0;
    else           wN = 0.5;

    emf->Ee[KDIR](i,j,k)  +=   wS*DEZ_DYP(k,j-1,i-1) + (1.0-wS)*DEZ_DYP(k,j-1,i)
                            - wN*DEZ_DYM(k,j,i-1)   - (1.0-wN)*DEZ_DYM(k,j,i);

    // 3b. Span Y - Faces:    dEz/dx

    sy = emf->svy(i-1,j,k);
    sy = emf->sv[JDIR](i-1,j,k);
    if   (sy != 0) wW = sy > 0 ? 1.0:0.0;
    else           wW = 0.5;

    sy = emf->svy(i,j,k);
    sy = emf->sv[JDIR](i,j,k);

    if   (sy != 0) wE = sy > 0 ? 1.0:0.0;
    else           wE = 0.5;

    emf->Ee[KDIR](i,j,k)  +=   wW*DEZ_DXP(k,j-1,i-1) + (1.0-wW)*DEZ_DXP(k,j,i-1)
                             - wE*DEZ_DXM(k,j-1,i)   - (1.0-wE)*DEZ_DXM(k,j,i);

  }}}
  #endif

#endif
}
#undef DEX_DYP
#undef DEX_DZP
#undef DEY_DXP
#undef DEY_DZP
#undef DEZ_DXP
#undef DEZ_DYP
#undef DEX_DYM
#undef DEX_DZM
#undef DEY_DXM
#undef DEY_DZM
#undef DEZ_DXM
#undef DEZ_DYM

////////////////////////////////////////////////////////////////////////
/*!
  Reconstruct electric field at faces to the edges.
  The electric field interpolated from the 1D Riemann solver and
  defined as E = E(pnt) + 2*E(diff), that is, the sum of the smooth
  flux term plust \e twice the diffusive part.
*/
////////////////////////////////////////////////////////////////////////
void CT_EMF_Flux(const Data *data, const EMF *emf, Grid *grid, RBox *box)
{
#if DIMENSIONS > 1
  int i, j, k;
  int lim;
  int ni, nj;

  #if CT_ENERGY_CORRECTION > 1 
  QuitPLUTO("! Conservative CT energy correction unavailable for CT_EMF_Flux",1);
  #endif

#if RECONSTRUCTION == LINEAR
  #if LIMITER == DEFAULT
  lim = MC_LIM;
  #else
  lim = LIMITER;
  #endif
#else
  lim = RECONSTRUCTION;
#endif

  long int size_tot = grid->ntot[KDIR]*grid->ntot[JDIR]*grid->ntot[IDIR];

  int ibeg = box->ibeg, iend = box->iend+INCLUDE_IDIR;
  int jbeg = box->jbeg, jend = box->jend+INCLUDE_JDIR;
  int kbeg = box->kbeg, kend = box->kend+INCLUDE_KDIR;

  #if (INCLUDE_KDIR) && (INCLUDE_JDIR)
  auto &Ex1e = emf->Ee[IDIR];
  #endif
  #if (INCLUDE_KDIR) && (INCLUDE_IDIR)
  auto &Ex2e = emf->Ee[JDIR];
  #endif
  #if (INCLUDE_JDIR) && (INCLUDE_IDIR)
  auto &Ex3e = emf->Ee[KDIR];
  #endif

  RBox box_rec;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);

  // ------------------------------------------------------
  // X1. Reconstruct along the x1-direction:
  //
  //     o Ezj(j-1/2) and Dy(j-1/2) --> (i-1/2, j-1/2, k)
  //     o Eyk(k-1/2) and Dz(k-1/2) --> (i-1/2, j, k-1/2)
  // ------------------------------------------------------
  
#if INCLUDE_IDIR
  ARRAY_STRIDES (grid, IDIR, ni, nj);

  #if INCLUDE_JDIR
  ArrayReconstruct<IDIR> (data, emf->e[KDIR][JDIR],     JDIR, lim, grid, &box_rec, 0); 
  ArrayReconstruct<IDIR> (data, emf->e_dff[KDIR][JDIR], JDIR, lim, grid, &box_rec, 1); 
  #endif

  #if INCLUDE_KDIR
  ArrayReconstruct<IDIR> (data, emf->e[JDIR][KDIR],     KDIR, lim, grid, &box_rec, 2); 
  ArrayReconstruct<IDIR> (data, emf->e_dff[JDIR][KDIR], KDIR, lim, grid, &box_rec, 3); 
  #endif

  #pragma acc parallel loop collapse(2) present(emf, grid)
  #pragma omp target teams distribute parallel for collapse(2)
  for (k = kbeg; k <= kend; k++){
  for (j = jbeg; j <= jend; j++){

    #if INCLUDE_JDIR
    long int offset = ni*(j + nj*k);
    long int offset1 = ni*(j + nj*k) + size_tot;
    Ary1D EzjL(&data->sweep->vL[offset],ni);
    Ary1D EzjR(&data->sweep->vR[offset],ni);
    Ary1D dzjL(&data->sweep->vL[offset1],ni);
    Ary1D dzjR(&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (i = ibeg; i <= iend; i++){
      Ex3e(i,j,k) = 0.25*(EzjL(i) + EzjR(i)) + 0.5*(dzjL(i) + dzjR(i));
    }
    #endif  // INCLUDE_JDIR 

    #if INCLUDE_KDIR
    long int offset2 = ni*(j + nj*k) + size_tot*2;
    long int offset3 = ni*(j + nj*k) + size_tot*3;
    Ary1D EykL(&data->sweep->vL[offset2],ni);
    Ary1D EykR(&data->sweep->vR[offset2],ni);
    Ary1D dykL(&data->sweep->vL[offset3],ni);
    Ary1D dykR(&data->sweep->vR[offset3],ni);

    #pragma acc loop vector
    for (i = ibeg; i <= iend; i++){
      Ex2e(i,j,k) = 0.25*(EykL(i) + EykR(i)) + 0.5*(dykL(i) + dykR(i));
    }
    #endif  // INCLUDE_KDIR 

  }}
  #endif

  // ------------------------------------------------------
  // X2. Reconstruct along the x2-direction:
  //
  //     o Ezi(i-1/2) and Dx(i-1/2) --> (i-1/2, j-1/2, k)
  //     o Exk(k-1/2) and Dz(k-1/2) --> (i, j-1/2, k-1/2)
  // ------------------------------------------------------

  #if INCLUDE_JDIR

  ARRAY_STRIDES (grid, JDIR, ni, nj);

  #if INCLUDE_IDIR
  ArrayReconstruct<JDIR> (data, emf->e[KDIR][IDIR],     IDIR, lim, grid, &box_rec, 0); 
  ArrayReconstruct<JDIR> (data, emf->e_dff[KDIR][IDIR], IDIR, lim, grid, &box_rec, 1); 
  #endif

  #if INCLUDE_KDIR
  ArrayReconstruct<JDIR> (data, emf->e[IDIR][KDIR],     KDIR, lim, grid, &box_rec, 2); 
  ArrayReconstruct<JDIR> (data, emf->e_dff[IDIR][KDIR], KDIR, lim, grid, &box_rec, 3); 
  #endif
  
  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(emf, grid)
  for (k = kbeg; k <= kend; k++){
  for (i = ibeg; i <= iend; i++){
     
    #if INCLUDE_IDIR
    long int offset  = ni*(i + nj*k);
    long int offset1 = ni*(i + nj*k) + size_tot;
    Ary1D EziL(&data->sweep->vL[offset],ni);
    Ary1D EziR(&data->sweep->vR[offset],ni);
    Ary1D dziL(&data->sweep->vL[offset1],ni);
    Ary1D dziR(&data->sweep->vR[offset1],ni);
    #pragma acc loop vector
    for (j = jbeg; j <= jend; j++){
      Ex3e(i,j,k) += 0.25*(EziL(j) + EziR(j)) + 0.5*(dziL(j) + dziR(j));
    }
    #endif // INCLUDE_IDIR 

    #if INCLUDE_KDIR
    long int offset2 = ni*(i + nj*k) + size_tot*2;
    long int offset3 = ni*(i + nj*k) + size_tot*3;
    Ary1D ExkL(&data->sweep->vL[offset2],ni);
    Ary1D ExkR(&data->sweep->vR[offset2],ni);
    Ary1D dxkL(&data->sweep->vL[offset3],ni);
    Ary1D dxkR(&data->sweep->vR[offset3],ni);
    #pragma acc loop vector
    for (j = jbeg; j <= jend; j++){
      Ex1e(i,j,k) = 0.25*(ExkL(j) + ExkR(j)) + 0.5*(dxkL(j) + dxkR(j));
    }
    #endif  // INCLUDE_KDIR 

  }}
  #endif

  // ------------------------------------------------------
  // X3. Reconstruct along the x3-direction:
  //
  //     o Eyi(i-1/2) and Dx(i-1/2) --> (i-1/2, j, k-1/2)
  //     o Exj(j-1/2) and Dy(j-1/2) --> (i, j-1/2, k-1/2)
  // ------------------------------------------------------

#if INCLUDE_KDIR

  ARRAY_STRIDES (grid, KDIR, ni, nj);

  #if INCLUDE_IDIR
  ArrayReconstruct<KDIR> (data, emf->e[JDIR][IDIR],     IDIR, lim, grid, &box_rec, 0); 
  ArrayReconstruct<KDIR> (data, emf->e_dff[JDIR][IDIR], IDIR, lim, grid, &box_rec, 1); 
  #endif

  #if INCLUDE_JDIR
  ArrayReconstruct<KDIR> (data, emf->e[IDIR][JDIR],     JDIR, lim, grid, &box_rec, 2); 
  ArrayReconstruct<KDIR> (data, emf->e_dff[IDIR][JDIR], JDIR, lim, grid, &box_rec, 3); 
  #endif
  
  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(emf, grid)
  for (j = jbeg; j <= jend; j++){
  for (i = ibeg; i <= iend; i++){

    #if INCLUDE_IDIR
    long int offset = ni*(i + nj*j);
    long int offset1 = ni*(i + nj*j) + size_tot;
    Ary1D EyiL(&data->sweep->vL[offset],ni);
    Ary1D EyiR(&data->sweep->vR[offset],ni);
    Ary1D dyiL(&data->sweep->vL[offset1],ni);
    Ary1D dyiR(&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (k = kbeg; k <= kend; k++){
     Ex2e(i,j,k) += 0.25*(EyiL(k) + EyiR(k)) + 0.5*(dyiL(k) + dyiR(k));
    }
    #endif // INCLUDE_IDIR 

    #if INCLUDE_JDIR
    long int offset2 = ni*(i + nj*j) + size_tot*2;
    long int offset3 = ni*(i + nj*j) + size_tot*3;
    Ary1D ExjL(&data->sweep->vL[offset2],ni);
    Ary1D ExjR(&data->sweep->vR[offset2],ni);
    Ary1D dxjL(&data->sweep->vL[offset3],ni);
    Ary1D dxjR(&data->sweep->vR[offset3],ni);

    #pragma acc loop vector
    for (k = kbeg; k <= kend; k++){
      Ex1e(i,j,k) += 0.25*(ExjL(k) + ExjR(k)) + 0.5*(dxjL(k) + dxjR(k));
    }
    #endif // INCLUDE_JDIR 

  }}
  #endif

#endif
}

////////////////////////////////////////////////////////////////////////
/*!
  Reconstruct the electric field to zone edge using the general
  UCT formalism,
  
  E = (aL*vL[i]*bL[i] + aR*vR[i]*bR[i]) +- (dR*bR - dL*bL)
  
  where the a and d coefficients are retrieved from the 1D Riemann solver
  at zone edges.
  This function is used by UCT_HLL, UCT_HLLD and UCT_GFORCE
*/
////////////////////////////////////////////////////////////////////////
void CT_EMF_Riemann2D(const Data *data, const EMF *emf, Grid *grid, RBox *box)
{
#if DIMENSIONS > 1

  int i, j, k;
  int ni, nj;
  int ibeg = box->ibeg, iend = box->iend+INCLUDE_IDIR;
  int jbeg = box->jbeg, jend = box->jend+INCLUDE_JDIR;
  int kbeg = box->kbeg, kend = box->kend+INCLUDE_KDIR;

  long int size_tot = grid->ntot[KDIR]*grid->ntot[JDIR]*grid->ntot[IDIR];

  #ifdef HIGH_ORDER
  int ns = (HO_AVERAGE < 3 ? 1:2);
  const Ary3D *Vs = data->Vps;
  #else
  const Ary3D *Vs = data->Vs;
  #endif
  
  #if RECONSTRUCTION == LINEAR
  int recV = (LIMITER == DEFAULT ? VANLEER_LIM:LIMITER);
  int recB = MC_LIM;
  #else
  int recV = RECONSTRUCTION;
  int recB = RECONSTRUCTION;
  #endif
  
  #if BACKGROUND_FIELD == YES
  double *x1 = grid->xC[IDIR], *x1L = grid->xL[IDIR];
  double *x2 = grid->xC[JDIR], *x2L = grid->xL[JDIR];
  double *x3 = grid->xC[KDIR], *x3L = grid->xL[KDIR];
  RunConfig &run_config = *(data->run_config);
  #endif

  #if (INCLUDE_KDIR) && (INCLUDE_JDIR)
  auto &Ex1e = emf->Ee[IDIR];
  #endif
  #if (INCLUDE_KDIR) && (INCLUDE_IDIR)
  auto &Ex2e = emf->Ee[JDIR];
  #endif
  #if (INCLUDE_JDIR) && (INCLUDE_IDIR)
  auto &Ex3e = emf->Ee[KDIR];
  #endif

  RBox box_rec;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);

  mynvtxstart_("CT_EMF_Riemann2D_Allocation",YELLOW);

  // ------------------------------------------------------
  // X1a. Reconstruct along the x1-direction:
  //
  //      o By(j-1/2) and -vx(j-1/2) --> (i-1/2, j-1/2, k)
  //      o Initialize Ex3 at (i-1/2, j-1/2, k)
  // ------------------------------------------------------

#if INCLUDE_IDIR

  #ifdef HIGH_ORDER
  ibeg = box->ibeg,                   iend = box->iend + INCLUDE_IDIR;
  jbeg = box->jbeg,                   jend = box->jend + INCLUDE_JDIR;
  kbeg = box->kbeg - ns*INCLUDE_KDIR, kend = box->kend + INCLUDE_KDIR*ns;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);
  #endif

  ARRAY_STRIDES (grid, IDIR, ni, nj);

  #if INCLUDE_JDIR
  ArrayReconstruct<IDIR> (data, Vs[BX2s],           JDIR, recB, grid, &box_rec, 0); 
  ArrayReconstruct<IDIR> (data, emf->e[KDIR][JDIR], JDIR, recV, grid, &box_rec, 1); 

  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(data, emf, grid)
  for (k = kbeg; k <= kend; k++){
  for (j = jbeg; j <= jend; j++){
    long int offset0 = ni*(j + nj*k);
    long int offset1 = offset0 + size_tot;

    Ary1D byL(&data->sweep->vL[offset0],ni);
    Ary1D byR(&data->sweep->vR[offset0],ni);
    Ary1D vL (&data->sweep->vL[offset1],ni);
    Ary1D vR (&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (i = ibeg; i <= iend; i++){

      #if BACKGROUND_FIELD == YES
      {
      double Bgf[3];
      State state;
      STATE_SET(state, NULL, NULL, Bgf, x1L[i], x2L[j], x3[k]);
      BackgroundField (state, run_config);
      byL(i) += state.Bgf[JDIR];
      byR(i) += state.Bgf[JDIR];
      }
      #endif

      #if CT_EMF_AVERAGE == UCT_GFORCE
      double aL = 0.5;
      double aR = 0.5;
      #else
      double aL = 0.5*(emf->aL[IDIR](i,j-1,k) + emf->aL[IDIR](i,j,k));
      double aR = 0.5*(emf->aR[IDIR](i,j-1,k) + emf->aR[IDIR](i,j,k));
      #endif
      double dL = 0.5*(emf->dL[IDIR](i,j-1,k) + emf->dL[IDIR](i,j,k));
      double dR = 0.5*(emf->dR[IDIR](i,j-1,k) + emf->dR[IDIR](i,j,k));

      #if CT_EMF_AVERAGE == UCT_HLL && defined(UCT_HLL_AXIS) && UCT_HLL_AXIS == IDIR
      reconstruct_hll_edge<JDIR>(data, grid, i, j, k, aL, aR, byL(i), byR(i));
      #endif
      double phi = dR*byR(i) - dL*byL(i);
      Ex3e(i,j,k) = (aL*vL(i)*byL(i) + aR*vR(i)*byR(i)) + phi;

      #if CT_ENERGY_CORRECTION > 1
      emf->Bx2ez(i,j,k)    = aL*byL(i) + aR*byR(i);
      emf->Ex3e_phi(i,j,k) = phi;
emf->Ex3e_phix(i,j,k) = phi;
      #endif
    }
  }}
  #endif  // INCLUDE_JDIR 

  // ------------------------------------------------------
  // X1b. Reconstruct along the x1-direction:
  //
  //      o Bz(k-1/2) and vx(k-1/2) --> (i-1/2, j, k-1/2)
  //      o Initialize Ex2 at (i-1/2, j, k-1/2)
  // ------------------------------------------------------

  #ifdef HIGH_ORDER
  ibeg = box->ibeg,                   iend = box->iend + INCLUDE_IDIR;
  jbeg = box->jbeg - ns*INCLUDE_JDIR, jend = box->jend + INCLUDE_JDIR*ns;
  kbeg = box->kbeg,                   kend = box->kend + INCLUDE_KDIR;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);
  #endif

  #if INCLUDE_KDIR
  ArrayReconstruct<IDIR> (data, Vs[BX3s],           KDIR, recB, grid, &box_rec, 0); 
  ArrayReconstruct<IDIR> (data, emf->e[JDIR][KDIR], KDIR, recV, grid, &box_rec, 1); 

  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(data, emf, grid)
  for (k = kbeg; k <= kend; k++){
  for (j = jbeg; j <= jend; j++){
    long int offset0 = ni*(j + nj*k);
    long int offset1 = offset0 + size_tot;

    Ary1D bzL(&data->sweep->vL[offset0],ni);
    Ary1D bzR(&data->sweep->vR[offset0],ni);
    Ary1D vL(&data->sweep->vL[offset1],ni);
    Ary1D vR(&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (i = ibeg; i <= iend; i++){

      #if BACKGROUND_FIELD == YES
      {
      double Bgf[3];
      State state;
      STATE_SET(state, NULL, NULL, Bgf, x1L[i], x2[j], x3L[k]);
      BackgroundField (state, run_config);
      bzL(i) += state.Bgf[KDIR];
      bzR(i) += state.Bgf[KDIR];
      }
      #endif

      #if CT_EMF_AVERAGE == UCT_GFORCE
      double aL = 0.5;
      double aR = 0.5;
      #else
      double aL = 0.5*(emf->aL[IDIR](i,j,k-1) + emf->aL[IDIR](i,j,k));
      double aR = 0.5*(emf->aR[IDIR](i,j,k-1) + emf->aR[IDIR](i,j,k));
      #endif
      double dL = 0.5*(emf->dL[IDIR](i,j,k-1) + emf->dL[IDIR](i,j,k));
      double dR = 0.5*(emf->dR[IDIR](i,j,k-1) + emf->dR[IDIR](i,j,k));

      #if CT_EMF_AVERAGE == UCT_HLL && defined(UCT_HLL_AXIS) && UCT_HLL_AXIS == IDIR
      reconstruct_hll_edge<KDIR>(data, grid, i, j, k, aL, aR, bzL(i), bzR(i));
      #endif
      double phi = dR*bzR(i) - dL*bzL(i);
      Ex2e(i,j,k) = (aL*vL(i)*bzL(i) + aR*vR(i)*bzR(i)) - phi;

      #if CT_ENERGY_CORRECTION > 1
      emf->Bx3ey(i,j,k)    = aL*bzL(i) + aR*bzR(i);
      emf->Ex2e_phi(i,j,k) = -phi;
      #endif
    }
  }}
  #endif  // INCLUDE_KDIR 
#endif // endif INCLUDE_IDIR 

  // ------------------------------------------------------
  // X2a. Reconstruct along the x2-direction:
  //
  //      o Bz(k-1/2) and -vy(k-1/2)  --> (i, j-1/2, k-1/2)
  //      o Initialize Ex1 at (i,j-1/2, k-1/2)
  // ------------------------------------------------------

#if INCLUDE_JDIR

  #ifdef HIGH_ORDER
  ibeg = box->ibeg - ns*INCLUDE_IDIR, iend = box->iend + INCLUDE_IDIR*ns;
  jbeg = box->jbeg,                   jend = box->jend + INCLUDE_JDIR;
  kbeg = box->kbeg,                   kend = box->kend + INCLUDE_KDIR;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);
  #endif

  ARRAY_STRIDES (grid, JDIR, ni, nj);

  #if INCLUDE_KDIR
  ArrayReconstruct<JDIR> (data, Vs[BX3s],           KDIR, recB, grid, &box_rec, 0); 
  ArrayReconstruct<JDIR> (data, emf->e[IDIR][KDIR], KDIR, recV, grid, &box_rec, 1); 

  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(data, emf, grid)
  for (k = kbeg; k <= kend; k++){
  for (i = ibeg; i <= iend; i++){
    long int offset0 = ni*(i + nj*k);
    long int offset1 = offset0 + size_tot;

    Ary1D bzL(&data->sweep->vL[offset0],ni);
    Ary1D bzR(&data->sweep->vR[offset0],ni);
    Ary1D vL (&data->sweep->vL[offset1],ni);
    Ary1D vR (&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (j = jbeg; j <= jend; j++){

      #if BACKGROUND_FIELD == YES
      {
      double Bgf[3];
      State state;
      STATE_SET(state, NULL, NULL, Bgf, x1[i], x2L[j], x3L[k]);
      BackgroundField (state, run_config);
      bzL(j) += state.Bgf[KDIR];
      bzR(j) += state.Bgf[KDIR];
      }
      #endif

      #if CT_EMF_AVERAGE == UCT_GFORCE
      double aL = 0.5;
      double aR = 0.5;
      #else
      double aL = 0.5*(emf->aL[JDIR](i,j,k-1) + emf->aL[JDIR](i,j,k));
      double aR = 0.5*(emf->aR[JDIR](i,j,k-1) + emf->aR[JDIR](i,j,k));
      #endif
      double dL = 0.5*(emf->dL[JDIR](i,j,k-1) + emf->dL[JDIR](i,j,k));
      double dR = 0.5*(emf->dR[JDIR](i,j,k-1) + emf->dR[JDIR](i,j,k));

      #if CT_EMF_AVERAGE == UCT_HLL && defined(UCT_HLL_AXIS) && UCT_HLL_AXIS == JDIR
      reconstruct_hll_edge<KDIR>(data, grid, i, j, k, aL, aR, bzL(j), bzR(j));
      #endif
      double phi = dR*bzR(j) - dL*bzL(j);
      Ex1e(i,j,k) = (aL*vL(j)*bzL(j) + aR*vR(j)*bzR(j)) + phi;

      #if CT_ENERGY_CORRECTION > 1
      emf->Bx3ex(i,j,k) = aL*bzL(j) + aR*bzR(j);
      emf->Ex1e_phi(i,j,k) = phi;
      #endif
    }
  }}
  #endif // INCLUDE_KDIR 

  // ------------------------------------------------------
  // X2b. Reconstruct along the x2-direction:
  // 
  //      o Bx(i-1/2) and vy(i-1/2) --> (i-1/2, j-1/2, k)
  //      o Complete Ex3 at (i-1/2,j-1/2, k)
  // ------------------------------------------------------

  #ifdef HIGH_ORDER
  ibeg = box->ibeg,                   iend = box->iend + INCLUDE_IDIR;
  jbeg = box->jbeg,                   jend = box->jend + INCLUDE_JDIR;
  kbeg = box->kbeg - ns*INCLUDE_KDIR, kend = box->kend + INCLUDE_KDIR*ns;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);
  #endif

  #if INCLUDE_IDIR
  ArrayReconstruct<JDIR> (data, Vs[BX1s],           IDIR, recB, grid, &box_rec, 0); 
  ArrayReconstruct<JDIR> (data, emf->e[KDIR][IDIR], IDIR, recV, grid, &box_rec, 1); 

  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(data, emf, grid)
  for (k = kbeg; k <= kend; k++){
  for (i = ibeg; i <= iend; i++){
    long int offset0 = ni*(i + nj*k);
    long int offset1 = offset0 + size_tot;

    Ary1D bxL(&data->sweep->vL[offset0],ni);
    Ary1D bxR(&data->sweep->vR[offset0],ni);
    Ary1D vL(&data->sweep->vL[offset1],ni);
    Ary1D vR(&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (j = jbeg; j <= jend; j++){

      #if BACKGROUND_FIELD == YES
      {
      double Bgf[3];
      State state;
      STATE_SET(state, NULL, NULL, Bgf, x1L[i], x2L[j], x3[k]);
      BackgroundField (state, run_config);
      bxL(j) += state.Bgf[IDIR];
      bxR(j) += state.Bgf[IDIR];
      }
      #endif

      #if CT_EMF_AVERAGE == UCT_GFORCE
      double aL = 0.5;
      double aR = 0.5;
      #else
      double aL = 0.5*(emf->aL[JDIR](i-1,j,k) + emf->aL[JDIR](i,j,k));
      double aR = 0.5*(emf->aR[JDIR](i-1,j,k) + emf->aR[JDIR](i,j,k));
      #endif
      double dL = 0.5*(emf->dL[JDIR](i-1,j,k) + emf->dL[JDIR](i,j,k));
      double dR = 0.5*(emf->dR[JDIR](i-1,j,k) + emf->dR[JDIR](i,j,k));

      #if CT_EMF_AVERAGE == UCT_HLL && defined(UCT_HLL_AXIS) && UCT_HLL_AXIS == JDIR
      reconstruct_hll_edge<IDIR>(data, grid, i, j, k, aL, aR, bxL(j), bxR(j));
      #endif
      double phi = dR*bxR(j) - dL*bxL(j);
      Ex3e(i,j,k) += (aL*vL(j)*bxL(j) + aR*vR(j)*bxR(j)) - phi;

      #if CT_ENERGY_CORRECTION > 1
      emf->Bx1ez(i,j,k) = aL*bxL(j) + aR*bxR(j);
      emf->Ex3e_phi(i,j,k) -= phi;
emf->Ex3e_phiy(i,j,k) = phi;
      #endif
    }
  }}
  #endif // INCLUDE_IDIR 
#endif // endif INCLUDE_JDIR 

  // ------------------------------------------------------
  // X3a. Reconstruct along the x3-direction:
  //
  //      o Bx(i-1/2) and -vz(i-1/2)  -->  (i-1/2, j, k-1/2)
  //      o Complete Ex2 at (i-1/2,j,k-1/2)
  // ------------------------------------------------------

#if INCLUDE_KDIR

  #ifdef HIGH_ORDER
  ibeg = box->ibeg,                   iend = box->iend + INCLUDE_IDIR;
  jbeg = box->jbeg - ns*INCLUDE_JDIR, jend = box->jend + INCLUDE_JDIR*ns;
  kbeg = box->kbeg,                   kend = box->kend + INCLUDE_KDIR;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);
  #endif

  ARRAY_STRIDES (grid, KDIR, ni, nj);

  #if INCLUDE_IDIR
  ArrayReconstruct<KDIR> (data, Vs[BX1s],           IDIR, recB, grid, &box_rec, 0); 
  ArrayReconstruct<KDIR> (data, emf->e[JDIR][IDIR], IDIR, recV, grid, &box_rec, 1); 

  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(data, emf, grid) 
  for (j = jbeg; j <= jend; j++){
  for (i = ibeg; i <= iend; i++){
    long int offset0 = ni*(i + nj*j);
    long int offset1 = offset0 + size_tot;

    Ary1D bxL(&data->sweep->vL[offset0],ni);
    Ary1D bxR(&data->sweep->vR[offset0],ni);
    Ary1D vL (&data->sweep->vL[offset1],ni);
    Ary1D vR (&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (k = kbeg; k <= kend; k++){

      #if BACKGROUND_FIELD == YES
      {
      double Bgf[3];
      State state;
      STATE_SET(state, NULL, NULL, Bgf, x1L[i], x2[j], x3L[k]);
      BackgroundField (state, run_config);
      bxL(k) += state.Bgf[IDIR];
      bxR(k) += state.Bgf[IDIR];
      }
      #endif

      #if CT_EMF_AVERAGE == UCT_GFORCE
      double aL = 0.5;
      double aR = 0.5;
      #else
      double aL = 0.5*(emf->aL[KDIR](i-1,j,k) + emf->aL[KDIR](i,j,k));
      double aR = 0.5*(emf->aR[KDIR](i-1,j,k) + emf->aR[KDIR](i,j,k));
      #endif
      double dL = 0.5*(emf->dL[KDIR](i-1,j,k) + emf->dL[KDIR](i,j,k));
      double dR = 0.5*(emf->dR[KDIR](i-1,j,k) + emf->dR[KDIR](i,j,k));

      #if CT_EMF_AVERAGE == UCT_HLL && defined(UCT_HLL_AXIS) && UCT_HLL_AXIS == KDIR
      reconstruct_hll_edge<IDIR>(data, grid, i, j, k, aL, aR, bxL(k), bxR(k));
      #endif
      double phi = dR*bxR(k) - dL*bxL(k);
      Ex2e(i,j,k) += (aL*vL(k)*bxL(k) + aR*vR(k)*bxR(k)) + phi;

      #if CT_ENERGY_CORRECTION > 1
      emf->Bx1ey(i,j,k) = aL*bxL(k) + aR*bxR(k);
      emf->Ex2e_phi(i,j,k) += phi;
      #endif
    }
  }}
  #endif // INCLUDE_IDIR 

  // ------------------------------------------------------
  // X3b. Reconstruct along the x3-direction:
  //
  //      o By(j-1/2) and vz(j-1/2)  --> (i, j-1/2, k-1/2)
  //      o Complete Ex1 at (i, j-1/2, k-1/2)
  // ------------------------------------------------------

  #ifdef HIGH_ORDER
  ibeg = box->ibeg - ns*INCLUDE_IDIR, iend = box->iend + INCLUDE_IDIR*ns;
  jbeg = box->jbeg,                   jend = box->jend + INCLUDE_JDIR;
  kbeg = box->kbeg,                   kend = box->kend + INCLUDE_KDIR;
  RBoxDefine(ibeg, iend, jbeg, jend, kbeg, kend, &box_rec);
  #endif

  #if INCLUDE_JDIR
  ArrayReconstruct<KDIR> (data, Vs[BX2s],           JDIR, recB, grid, &box_rec, 0); 
  ArrayReconstruct<KDIR> (data, emf->e[IDIR][JDIR], JDIR, recV, grid, &box_rec, 1); 

  #pragma omp target teams distribute parallel for collapse(2)
  #pragma acc parallel loop collapse(2) present(data, emf, grid) 
  for (j = jbeg; j <= jend; j++){
  for (i = ibeg; i <= iend; i++){

    long int offset0 = ni*(i + nj*j);
    long int offset1 = offset0 + size_tot;

    Ary1D byL(&data->sweep->vL[offset0],ni);
    Ary1D byR(&data->sweep->vR[offset0],ni);
    Ary1D vL (&data->sweep->vL[offset1],ni);
    Ary1D vR (&data->sweep->vR[offset1],ni);

    #pragma acc loop vector
    for (k = kbeg; k <= kend; k++){

      #if BACKGROUND_FIELD == YES
      {
      double Bgf[3];
      State state;
      STATE_SET(state, NULL, NULL, Bgf, x1[i], x2L[j], x3L[k]);
      BackgroundField (state, run_config);
      byL(k) += state.Bgf[JDIR];
      byR(k) += state.Bgf[JDIR];
      }
      #endif

      #if CT_EMF_AVERAGE == UCT_GFORCE
      double aL = 0.5;
      double aR = 0.5;
      #else
      double aL = 0.5*(emf->aL[KDIR](i,j-1,k) + emf->aL[KDIR](i,j,k));
      double aR = 0.5*(emf->aR[KDIR](i,j-1,k) + emf->aR[KDIR](i,j,k));
      #endif
      double dL = 0.5*(emf->dL[KDIR](i,j-1,k) + emf->dL[KDIR](i,j,k));
      double dR = 0.5*(emf->dR[KDIR](i,j-1,k) + emf->dR[KDIR](i,j,k));

      #if CT_EMF_AVERAGE == UCT_HLL && defined(UCT_HLL_AXIS) && UCT_HLL_AXIS == KDIR
      reconstruct_hll_edge<JDIR>(data, grid, i, j, k, aL, aR, byL(k), byR(k));
      #endif
      double phi = dR*byR(k) - dL*byL(k);
      Ex1e(i,j,k) += (aL*vL(k)*byL(k) + aR*vR(k)*byR(k)) - phi;

      #if CT_ENERGY_CORRECTION > 1
      emf->Bx2ex(i,j,k) = aL*byL(k) + aR*byR(k);
      emf->Ex1e_phi(i,j,k) -= phi;
      #endif
    }
  }}
  #endif // INCLUDE_JDIR 
#endif // endif INCLUDE_KDIR 

  mynvtxstop_();

#endif
}

////////////////////////////////////////////////////////////////////////
#ifdef CT_AXIAL_DIR

namespace {

// Shared axial reconstruction for the FV states and CT edge electric fields.
// Index follows grid order, independent of the sweep array permutation.
constexpr int D=CT_AXIAL_DIR;
constexpr int P=(D+1)%3, S=(D+2)%3;

struct Index {
  int i,j,k;
  int operator[](int t) const {return t==0?i:(t==1?j:k);}
  template<int T> Index shift(int a) const {
    return {i+(T==0)*a,j+(T==1)*a,k+(T==2)*a};
  }
  template<class Array, class... Args>
  auto get(const Array &x,Args... args) const {return x(i,j,k,args...);}
};

// Only the factor of the edge scale h_C that varies along D is needed.
// CT_Update multiplies the returned physical EMF by the edge length.
constexpr bool radial=(GEOMETRY!=CARTESIAN && D==IDIR);
constexpr bool polar=(GEOMETRY==SPHERICAL && D==JDIR);
inline bool regular(const Grid *g,int face) {
  // Keep both components on the base scheme if the three-cell stencil
  // would touch/cross a coordinate singularity for either upwind sign.
  if constexpr(radial) return g->xL[D][face-2]>1.e-12;
  if constexpr(polar) return g->xL[D][face-2]>1.e-12 &&
                           g->xR[D][face+1]<3.141592653589793-1.e-12;
  return true;
}

template<int T>
inline double edge_scale(const Grid *g,Index edge) {
  if constexpr(GEOMETRY!=CARTESIAN && D==JDIR)
    return T==IDIR ? fabs(g->xL[IDIR][edge.i]) : fabs(g->xC[IDIR][edge.i]);
  if constexpr(GEOMETRY==SPHERICAL && D==KDIR) {
    const double r=T==IDIR ? fabs(g->xL[IDIR][edge.i]) : fabs(g->xC[IDIR][edge.i]);
    if constexpr(T==JDIR)return r*g->sL[edge.j];
    else return r*g->dmu[edge.j]/g->dx[JDIR][edge.j];
  }
  return 1.;
}

inline double cell_scale(const Grid *g,Index cell) {
  if constexpr(GEOMETRY!=CARTESIAN && D==JDIR)
    return fabs(g->xC[IDIR][cell.i]);
  if constexpr(GEOMETRY==SPHERICAL && D==KDIR)
    return fabs(g->xC[IDIR][cell.i])*g->dmu[cell.j]/g->dx[JDIR][cell.j];
  return 1.;
}

template<int T, class Sample>
inline double transport(const Grid *g,Index up,bool left,Sample sample) {
  constexpr int C=3-D-T;
  constexpr bool linear=radial && (GEOMETRY==SPHERICAL || C==JDIR);
  constexpr bool sine=polar && C==KDIR;
  const int u=up[D],face=u+int(left);
  const auto &h=g->dx[D];
  auto field=[&](int a){
    const double b=sample(up.shift<D>(a));
    const int m=u+a;
    if constexpr(linear) return g->xC[D][m]*b;
    if constexpr(sine) return g->dmu[m]/h[m]*b;
    return b;
  };
  const double b=field(0);
  const double dp=(field(1)-b)*(2.*h[u]/(h[u+1]+h[u]));
  const double dm=(b-field(-1))*(2.*h[u]/(h[u]+h[u-1]));
  const double inv=1./(h[u-1]+h[u]+h[u+1]);
  const double q=left?b+.5*(dp+h[u+1]*inv*(dm-dp)):b-.5*(dm+h[u-1]*inv*(dp-dm));
  if constexpr(linear) return q/g->xL[D][face];
  if constexpr(sine) return q/g->sL[face];
  return q;
}

// Minoshima, Miyoshi & Matsumoto (2019), Eqs. 38-42, adapted to
// orthogonal finite volumes. The signed face fluxes already include FOFC.
// A transverse gradient in the coefficient of (E_FV - E_Q) produces a
// spurious curl even when the two EMFs separately have zero curl. Use a
// single coefficient for both edge directions on each D face.
inline double variation(const Data *d,Index a0,Index a1,double enthalpy_factor) {
  const auto &v=d->Vc;
  const double rl=a0.get(v,RHO),rr=a1.get(v,RHO);
  const double pl=a0.get(v,PRS),pr=a1.get(v,PRS);
  const double dr=(rl-rr)/(rl+rr),dp=(pl-pr)/(pl+pr);
  double ig=1.,dv=0.,db=0.,bb=0.;
  for(int n=0;n<3;n++){
    const double l=a0.get(v,VX1+n),r=a1.get(v,VX1+n);
    const double a=a0.get(v,BX1+n),b=a1.get(v,BX1+n);
    ig-=.25*(l+r)*(l+r);
    dv+=(l-r)*(l-r);
    db+=(a-b)*(a-b);
    bb+=a*a+b*b;
  }
  return 4.*(dr*dr+dp*dp)+dv/fmax(ig,1.e-30)
      +2.*db/(bb+rl+rr+enthalpy_factor*(pl+pr));
}

// Shared by the two transverse edge directions and reused on local FOFC passes.
std::vector<double> axial_weights;

inline const double *plane_weights(const Data *d,const Grid *g,const RBox *box) {
  const int count=g->nint_glob[D]+1;
  auto offset=[&](int t){return g->beg[t]-g->gbeg[t]-g->lbeg[t];};
  const int start=offset(D);
  // The left ghost on a periodic boundary contains the last physical cell.
  const int firstP=-offset(P)-(g->lbound[P]==PERIODIC);
  const int firstS=-offset(S)-(g->lbound[S]==PERIODIC);
  static std::vector<double> maxima;
  auto &weights=axial_weights;
#if PCP_FOFC == YES
  // Only a subset of ranks may participate in a retry.
  if(fofc_cache::pass>0)return weights.data();
#endif
  maxima.assign(2*count,0.);
  weights.resize(g->ntot[D]);
  // V <= 16 for physical states, so both maxima >= 16/256 imply lambda=1.
  constexpr double limit=16./256.;
  const double gamma=d->run_config->gamma;
  const double enthalpy_factor=gamma/(gamma-1.);
  const Index lo{box->ibeg,box->jbeg,box->kbeg},hi{box->iend,box->jend,box->kend};
  for(int f=lo[D];f<=hi[D]+1;f++){
    double nt=0.,na=0.;
    const Index base=lo.shift<D>(f-lo[D]);
    for(int y=lo[S];y<=hi[S];y++){
      const Index row=base.shift<S>(y-lo[S]);
      for(int x=lo[P];x<=hi[P];x++){
        const Index right=row.shift<P>(x-lo[P]);
        na=fmax(na,variation(d,right.shift<D>(-1),right,enthalpy_factor));
        for(int l=-1;l<=0;l++){
          // Include transverse MPI seams but exclude physical ghost pairs.
          const Index q=right.shift<D>(l);
          if(x>firstP)nt=fmax(nt,variation(d,q,q.shift<P>(-1),enthalpy_factor));
          if(y>firstS)nt=fmax(nt,variation(d,q,q.shift<S>(-1),enthalpy_factor));
        }
        if(nt>=limit && na>=limit)break;
      }
      if(nt>=limit && na>=limit)break;
    }
    maxima[2*(f+start)]=nt;
    maxima[2*(f+start)+1]=na;
  }
#ifdef PARALLEL
  MPI_Allreduce(MPI_IN_PLACE,maxima.data(),2*count,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
#endif
  for(int f=lo[D];f<=hi[D]+1;f++){
    const double nt=maxima[2*(f+start)],na=maxima[2*(f+start)+1];
    const double small=fmin(nt,na),large=fmax(nt,na);
    const double r=small>0.?fmin(1.,256.*small/large):0.;
    weights[f]=regular(g,f)?r*r*(3.-2.*r):0.;
  }
  return weights.data();
}

#if CT_EMF_AVERAGE == UCT_HLL
// Each coefficient is the mean of two non-negative HLL face weights.
// A zero downwind weight implies both fans point the same way and both
// axial diffusion coefficients vanish. Leave the transverse solve intact.
template<int T>
inline void reconstruct_hll_edge(const Data *data, const Grid *grid, int i, int j, int k,
                                 double aL, double aR, double &left, double &right)
{
  const bool from_left = aR == 0. && aL > 0.;
  const bool from_right = aL == 0. && aR > 0.;
  if (data->use_flat || !(from_left || from_right)) return;
  const Index edge{i,j,k};
  const double weight = axial_weights[edge[D]];
  if (weight <= 0.) return;

  const Index up = edge.shift<D>(from_left ? -1 : 0);
  unsigned flags = 0;
  for (int l = -1; l <= 1; ++l) {
    const Index cell = up.shift<D>(l);
    flags |= cell.get(data->flag) | cell.shift<T>(-1).get(data->flag);
  }
  // MINMOD limits FV states only. Switching CT on that local mask adds curl.
  if (flags & (FLAG_FLAT | FLAG_PCP_FOFC)) return;

  const double q = transport<T>(grid, up, from_left, [&](Index x) {
    return x.get(data->Vs[T]);
  });
  double &field = from_left ? left : right;
  field = q + (1. - weight)*(field - q);
}
#else
template<int A, int B>
inline double edge(const Data *d,const EMF *emf,const Grid *g,int i,int j,int k,double weight) {
  constexpr int C=3-A-B;
  const auto &v=d->Vc;
  const auto &s=d->Vs;
  const auto &e=emf->e[C];
  constexpr int ax=A==0,ay=A==1,az=A==2,bx=B==0,by=B==1,bz=B==2;
  const int ia=i-ax,ja=j-ay,ka=k-az,ib=i-bx,jb=j-by,kb=k-bz;
  const int ix=ia-bx,jy=ja-by,kz=ka-bz;
  const int m=A==0?i:(A==1?j:k),n=B==0?i:(B==1?j:k);
  // Linear interpolation to the common edge, also on stretched meshes.
  const double wa=(g->xC[A][m]-g->xL[A][m])/(g->xC[A][m]-g->xC[A][m-1]);
  const double wb=(g->xC[B][n]-g->xL[B][n])/(g->xC[B][n]-g->xC[B][n-1]);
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
  const double rho=mean(RHO);
  const double pressure=mean(PRS);
  double vel[3],mag[3],ig=1.,bb=0.,vb=0.;
  for(int t=0;t<3;t++){
    vel[t]=mean(VX1+t);mag[t]=mean(BX1+t);
    ig-=vel[t]*vel[t];bb+=mag[t]*mag[t];vb+=vel[t]*mag[t];
  }
  const double gamma=d->run_config->gamma;
  const double w=rho+gamma/(gamma-1.)*pressure;
  const double magnetic_enthalpy=w+ig*bb+vb*vb;
  double corrected=0.;
  bool use_corrected=false;
  if constexpr(C!=D) {
    auto apply_correction=[&]() {
      constexpr int T=3-D-C;
      constexpr double sign=D==B?1.:-1.;
      const double vt=vel[T],vd=vel[D];
      const double sound=gamma*pressure/w;
      const double fast=(sound*w+ig*bb+vb*vb)/magnetic_enthalpy;
      if(vd*vd*(1.-fast)<=ig*fast)return false;

      const Index edge{i,j,k},prev=edge.shift<T>(-1);
      const double he=edge_scale<T>(g,edge);
      if(he<=1.e-14 || edge_scale<T>(g,prev)<=1.e-14)return false;
      const Index up=edge.shift<D>(vd>0.?-1:0);
      unsigned flags=0;
      for(int a=-1;a<=1;a++){
        const Index q=up.shift<D>(a);
        flags|=q.get(d->flag)|q.shift<T>(-1).get(d->flag);
      }
      // MINMOD limits FV slopes only. Switching the CT stencil on that mask
      // produces a transverse curl of the EMF mismatch.
      if(flags&(FLAG_PCP_FOFC|FLAG_FLAT))return false;

      // These metric factors are constant along the axial stencil.
      const double hl=cell_scale(g,prev),hr=cell_scale(g,edge);
      const double wt=T==A?wa:wb;
      const double q=transport<T>(g,up,vd>0.,[&](Index x){
        if(hl<=1.e-14 || hr<=1.e-14)return 0.;
        const double vl=x.shift<T>(-1).get(v,VX1+D)/hl;
        const double vr=x.get(v,VX1+D)/hr;
        return (he*(wt*vl+(1.-wt)*vr))*x.get(s[T]);
      });
      // B_D is already on the D face. Its physical jump vanishes for
      // constant B_D, even when transverse coordinate widths vary.
      const int t=edge[T];
      const auto &bd=s[D];
      const auto &width=g->dx[T];
      const double left=prev.get(bd),right=edge.get(bd);
      const double dl=(left-prev.shift<T>(-1).get(bd))/(width[t-2]+width[t-1]);
      const double dr=(edge.shift<T>(1).get(bd)-right)/(width[t]+width[t+1]);
      const double dc=(right-left)/(width[t-1]+width[t]);
      auto slope=[](double p,double q){return p*q>0.?2.*p*q/(p+q):0.;};
      const double jump=(right-left)-width[t-1]*slope(dl,dc)-width[t]*slope(dc,dr);
      const double alpha=(fabs(vt)*(1.-fast)+sqrt(ig*fast*((1.-fast)*(1.-vt*vt)+ig*fast)))/(1.-fast+ig*fast);
      corrected=sign*(q-vt*(wt*left+(1.-wt)*right)+.5*alpha*jump);
      return true;
    };
    use_corrected=weight>0. && !d->use_flat && apply_correction();
    if(use_corrected && weight>=1.)return corrected;
  }

  const double centralA=b(ca(ib,jb,kb),ca(i,j,k));
  const double centralB=a(cb(ia,ja,ka),cb(i,j,k));
  const double fullA=b(e[A](ib,jb,kb),e[A](i,j,k));
  const double fullB=a(e[B](ia,ja,ka),e[B](i,j,k));
  // Spectral radius of the two lab-frame RMHD Alfven characteristics.
  const double h=sqrt(magnetic_enthalpy);
  const double u=ig/(h+vb),l=ig/(h-vb);
  auto speed=[&](int t){return fmax(fabs(vel[t]+mag[t]*u),fabs(vel[t]-mag[t]*l));};
  const double sa=speed(A)+1.e-6,sb=speed(B)+1.e-6;
  const double theta=sa/(sa+sb);
  const double base=(1.-theta)*centralA+theta*centralB+(fullA-centralA)+(fullB-centralB);
  return use_corrected?base+weight*(corrected-base):base;
}

#endif

inline double coherence(const Data *data, Index upstream)
{
  const auto &v = data->Vc;
  double q = 1.0;

  // Include both one-sided intervals, since a single velocity jump can be
  // hidden when the two outer states agree.
  for (int side = -1; side <= 1; side += 2) {
    double left = 1.0, right = 1.0, cross = 1.0, dv2 = 0.0, proj = 0.0;
    for (int n = VX1; n <= VX3; ++n) {
      const double x = upstream.get(v, n);
      const double y = upstream.shift<D>(side).get(v, n);
      left  -= x*x;
      right -= y*y;
      cross -= x*y;
      dv2   += (y - x)*(y - x);
      proj  += x*(y - x);
    }
    if (left <= 0.0 || right <= 0.0 || cross <= 0.0) return 0.0;

    const double jump = (left*dv2 + proj*proj)/(cross*cross);
    const auto sound2 = [&](Index x) {
      const double p = x.get(v, PRS);
      const double gamma = data->run_config->gamma;
      return gamma*p/(x.get(v, RHO) + gamma/(gamma - 1.0)*p);
    };
    const double scale = std::min(sound2(upstream),
                                  sound2(upstream.shift<D>(side)));
    if (!(scale > jump)) return 0.0;
    const double s = 1.0 - jump/scale;
    q = std::min(q, s*s);
  }

  // Smoothly attenuate the correction in relativistic shear.
  const double q2 = q*q;
  return q2*q2;
}

} // namespace

#ifdef GPLUTO_CUCTR
// Construct edge electric fields from the final signed FV magnetic fluxes.
void CT_EMF_CUCTR(const Data *d, const EMF *emf, Grid *g, RBox *box)
{
  const double *weights=plane_weights(d,g,box);
  for(int k=box->kbeg;k<=box->kend+1;k++)
  for(int j=box->jbeg;j<=box->jend+1;j++)
  for(int i=box->ibeg;i<=box->iend+1;i++){
    const double weight=weights[Index{i,j,k}[D]];
    if(i<=box->iend)emf->Ee[0](i,j,k)=edge<1,2>(d,emf,g,i,j,k,weight);
    if(j<=box->jend)emf->Ee[1](i,j,k)=edge<2,0>(d,emf,g,i,j,k,weight);
    if(k<=box->kend)emf->Ee[2](i,j,k)=edge<0,1>(d,emf,g,i,j,k,weight);
  }
}

#endif

#if CT_EMF_AVERAGE == UCT_HLL
// The isotropic upper bound on the fast speed is (w*c_s^2+b^2)/(w+b^2).
// If even this cone is one-sided, the axial FV check needs no quartic.
// Near the bound, or for a wider cone, use the usual characteristics.
static inline bool axial_fast_cone_is_one_sided(const State &state)
{
  const double *v = state.v;
  const double speed2 = v[VX1]*v[VX1] + v[VX2]*v[VX2] + v[VX3]*v[VX3];
  if (speed2 < 1.e-14 || speed2 >= 1.) return false;
  const double vb = v[VX1]*v[BX1] + v[VX2]*v[BX2] + v[VX3]*v[BX3];
  const double field2 = v[BX1]*v[BX1] + v[BX2]*v[BX2] + v[BX3]*v[BX3];
  const double b2 = field2*(1. - speed2) + vb*vb;
  const double w = v[RHO]*state.h;
  const double axial = v[VX1+D]*v[VX1+D]*w*(1. - state.a2);
  const double wave = (1. - speed2)*(w*state.a2 + b2);
  return axial > wave + 64.*std::numeric_limits<double>::epsilon()*(w + b2);
}
#endif

// Work on the final PLM states (three-velocity, common normal B) before
// dispatch. Only primitive variables enter the RMHD characteristic bounds.
// The solver builds its own conserved states, CFL bound and physical fluxes.
void CT_ReconstructAxialFaces(Data *data, Grid *grid, RBox *box, const RBox *domain)
{
#if CT_EMF_AVERAGE == UCT_HLL
  // Compute once per RK stage, before the axial sweep, on the active domain.
  const double *weights = plane_weights(data, grid, domain);
#endif
  if (data->use_flat) return;
  int ni, nj, ib, ie, jb, je, kb, ke;
  ARRAY_STRIDES(grid, D, ni, nj);
  RBoxPermuteIndices<D>(box, ib, ie, jb, je, kb, ke);
  constexpr int p = BX1 + P, s = BX1 + S;
  // FOFC replaces the adjacent face fluxes after reconstruction. Keep the
  // high-order candidate independent of the evolving retry mask so that it
  // is the same when restored from the cache or reconstructed on a retry.
  constexpr unsigned mask = FLAG_MINMOD | FLAG_FLAT;

  for (int k = kb; k <= ke; ++k) {
    for (int j = jb; j <= je; ++j) {
      const long offset = long(NVAR)*ni*(j + nj*k);
      Ary2D vl(data->sweep->vL + offset, ni, NVAR);
      Ary2D vr(data->sweep->vR + offset, ni, NVAR);
      for (int i = ib; i <= ie + 1; ++i) {
#if CT_EMF_AVERAGE == UCT_HLL
        const double plane = weights[i];
        if (plane <= 0.) continue;
#else
        constexpr double plane = 1.;
        if (!regular(grid, i)) continue;
#endif
        // Fast waves bracket v_n. Opposing normal velocities cannot
        // produce a one-sided fan. Do not use a solver's viscosity speed.
        const double a = vl(i, VX1+D), b = vr(i, VX1+D);
        if (!((a > 0.0 && b > 0.0) || (a < 0.0 && b < 0.0))) continue;
        const bool left = a > 0.0;
        const Index face{D == IDIR ? i : j, D == IDIR ? j : (D == JDIR ? i : k),
                         D == KDIR ? i : k};
        const Index up = face.shift<D>(left ? -1 : 0);
        const unsigned flags = up.shift<D>(-1).get(data->flag) | up.get(data->flag)
                             | up.shift<D>(1).get(data->flag);
        if (flags & mask) continue;
        const double weight = plane * coherence(data, up);
        if (!(weight > 0.0)) continue;

        // Test one physical state at a time, equivalent to the Davis
        // bounds used by HLL_Speed. Recheck only the changed state.
        double v[NVAR];
        State state{};
        state.v = v;
        auto one_sided = [&]() {
#if CT_EMF_AVERAGE == UCT_HLL
          if (axial_fast_cone_is_one_sided(state)) return true;
#endif
          double lo, hi;
          MaxSignalSpeed<D>(state, lo, hi);
          return left ? (lo >= 0.0 && hi > 0.0) : (hi <= 0.0 && lo < 0.0);
        };
        auto load = [&](Ary2D &side) {
          for (int n = 0; n < NVAR; ++n) v[n] = side(i,n);
          SoundSpeed2(state, *data->run_config);
          return one_sided();
        };
        Ary2D &side = left ? vl : vr;
        if (!load(left ? vr : vl) || !load(side)) continue;

        const double qp = transport<P>(grid, up, left, [&](Index x){ return x.get(data->Vc,p); });
        const double qs = transport<S>(grid, up, left, [&](Index x){ return x.get(data->Vc,s); });
        v[p] = qp + (1.0 - weight)*(v[p] - qp);
        v[s] = qs + (1.0 - weight)*(v[s] - qs);
        // Ideal-gas enthalpy and sound speed are independent of B.
        if (one_sided()) {
          side(i,p) = v[p];
          side(i,s) = v[s];
        }
      }
    }
  }
}
#endif // CT_AXIAL_DIR
