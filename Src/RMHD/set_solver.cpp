////////////////////////////////////////////////////////////////////////
/*!
  \file
  \brief Return a pointer to a Riemann solver function.

  \author A. Mignone (mignone@to.infn.it)
  \date   Oct 16, 2020
*/
////////////////////////////////////////////////////////////////////////
#include "gpluto.hpp"

////////////////////////////////////////////////////////////////////////
RiemannSolver *SetSolver (const char *solver)
/*!
  Depending on the choice of the Riemann solver specified in
  pluto.ini, return a pointer to the corresponding Riemann solver
  function
*/
////////////////////////////////////////////////////////////////////////
{

  // 0. Set Pointers to different Riemann solvers

  if      (!strcmp(solver, "tvdlf"))     return (&LF_Solver_T);
  else if (!strcmp(solver, "gforce"))    return (&GFORCE_Solver_T);
  else if (!strcmp(solver, "hlld"))      return (&HLLD_Solver_T);
  else if (!strcmp(solver, "hllc"))      return (&HLLC_Solver_T);
  else if (!strcmp(solver, "hll"))       return (&HLL_Solver_T);
  #if PHYSICS == RMHD && EOS == IDEAL
  else if (!strcmp(solver, "hllem"))     return (&HLLEM_Solver_T);
  #endif

  string msg = string("! SetSolver(): solver '") + solver + "' not available";
  QuitPLUTO(msg, 1);
  return NULL;
}
