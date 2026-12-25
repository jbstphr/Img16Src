// VPF_Ut2a.h : CPU mid-level routines addition

#ifndef VPF_UT2A_H_INCLUDED
#define VPF_UT2A_H_INCLUDED

//==== 2D-HermiteLike Skew/Shear ====
//===================================
// it refers identifiers "1D-HermiteLike-spline ..." in "stdafv.h"
// "Shear>0":rotate CCW, "<0":rotate CW
// mask HerLikFo = FFFFh - fill by nearest known origin
//              <> FFFFh - or explicit short value within this mask
// flag HerLikFs =10000h - sharp spline
void BS2A_ShearCPU( int AFill, float AShear, tBS_Val *ADat, tBS_Val *ATmp,
  int AW0=0, int AH0=0, int AW1=0, int AW2=0 ); // shear by CPU
void BS2A_ShearCUDA( int AFill, float AShear, tBS_Val *ADat, tBS_Val *ATmp,
  int AW0=0, int AH0=0, int AW1=0, int AW2=0 ); // shear by CUDA
void BS2A_Shear( int AFill, float AShear, tBS_Val *ADat, tBS_Val *ATmpH, tBS_Val **ATmpD,
  int AW0=0, int AH0=0, int AW1=0, int AW2=0 ); // shear's wrapper

#endif // VPF_UT2_H_INCLUDED
