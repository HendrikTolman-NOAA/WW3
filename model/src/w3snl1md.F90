!> @file
!> @brief Bundles routines calculate nonlinear wave-wave interactions
!>  according to the Discrete Interaction Approximation (DIA).
!>
!> @author H. L. Tolman
!> @date   03-Sep-2012
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Bundles routines to calculate nonlinear wave-wave interactions
!>  according to the Discrete Interaction Approximation (DIA) of
!>  Hasselmann et al. (JPO, 1985).
!>
!> @author H. L. Tolman
!> @date   03-Sep-2012
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>

MODULE W3SNL1MD
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         08-Dec-2026 |
  !/                  +-----------------------------------+
  !/
  !/    04-Feb-2000 : Origination.                        ( version 2.00 )
  !/    09-May-2002 : Switch clean up.                    ( version 2.21 )
  !/    24-Dec-2004 : Multiple grid version.              ( version 3.06 )
  !/    29-May-2009 : Preparing distribution version.     ( version 3.14 )
  !/    03-Sep-2012 : Clean up of test output T0, T1      ( version 4.07 )
  !/    28-Feb-2023 : Adds GQM separate routines          ( version 7.07 )
  !/    04-Jul-2025 : Remove labelled statements          ( version X.XX )
  !/    08-Dec-2026 : GQM routines removed (DIA only)     ( version X.XX )
  !/
  !/    Copyright 2009 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !  1. Purpose :
  !
  !     Bundles routines calculate nonlinear wave-wave interactions
  !     according to the Discrete Interaction Approximation (DIA) of
  !     Hasselmann et al. (JPO, 1985).
  !
  !  2. Variables and types :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !     ----------------------------------------------------------------
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SNL1    Subr. Public   Calculate interactions.
  !      INSNL1    Subr. Public   Initialization routine.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !     See subroutine documentation.
  !
  !  5. Remarks :
  !
  !     - The Gaussian Quadrature Method (GQM, W3SNLGQM, INSNLGQM and
  !       their service routines, IQTYPE <= 0 in the SNL1 namelist) is
  !       removed from this module since 08-Dec-2026, as it is to become
  !       a separate option for nonlinear interactions. A model
  !       definition file with IQTYPE <= 0 is rejected by W3IOGR.
  !
  !  6. Switches :
  !
  !       !/S      Enable subroutine tracing.
  !       !/T(n)   Test output, see subroutines.
  !
  !  7. Source code :
  !
  !/ ------------------------------------------------------------------- /
  !/
  !/
  PUBLIC
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /

!>
!> @brief Calculate nonlinear interactions and the diagonal term of
!>  its derivative.
!>
!> @param[in] A       Action spectrum A(ISP) as a function of
!>                    direction (rad) and wavenumber.
!> @param[in] CG      Group velocities (dimension NK).
!> @param[in] KDMEAN  Mean relative depth.
!> @param[out] S      Source term.
!> @param[out] D      Diagonal term of derivative.
!>
!> @author H. L. Tolman
!> @date   06-Jun-2018
!>
  SUBROUTINE W3SNL1 (A, CG, KDMEAN, S, D)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         06-Jun-2018 |
    !/                  +-----------------------------------+
    !/
    !/    12-Jun-1996 : Final FORTRAN 77                    ( version 1.18 )
    !/    04-Feb-2000 : Upgrade to FORTRAN 90               ( version 2.00 )
    !/    09-May-2002 : Switch clean up.                    ( version 2.21 )
    !/    24-Dec-2004 : Multiple grid version.              ( version 3.06 )
    !/    03-Sep-2012 : Clean up of test output T0, T1      ( version 4.07 )
    !/    06-Jun-2018 : Add optional DEBUGSRC               ( version 6.04 )
    !/
    !  1. Purpose :
    !
    !     Calculate nonlinear interactions and the diagonal term of
    !     its derivative.
    !
    !  2. Method :
    !
    !     Discrete interaction approximation. (Hasselmann and Hasselmann
    !     1985; WAMDI group 1988)
    !
    !     The DIA is applied to the energy spectrum (instead of the action
    !     spectrum), for which is was originally developped. Because the
    !     frequency grid is invariant, the nonlinear interactions are
    !     calculated for the frequency spectrum, as in WAM. This requires
    !     only a single set of interpolation data which can be applied
    !     throughout the spatial domain. For deep water this is idenitical
    !     to a direct application to the wavenumber spectrum, for shallow
    !     water it is not. As the shallow water correction is nothing but
    !     a crude approximation, the choice between spectra is expected to
    !     be irrelevant.
    !
    !     The nonlinear interactions are calculated for two "mirror image"
    !     quadruplets as described in the manual. The central bin of these
    !     quadruples is placed on the discrete complonents of the spectrum,
    !     which requires interpolation to obtain other eneregy densities.
    !     The figure below defines the diferent basic counters and weights
    !     necessary for this interpolation.
    !
    !
    !               IFRM1  IFRM
    !                5        7    T |
    !          ITHM1  +------+     H +
    !                 |      |     E |      IFRP      IFRP1
    !                 |   \  |     T |       3           1
    !           ITHM  +------+     A +        +---------+  ITHP1
    !                6       \8      |        |         |
    !                                |        |  /      |
    !                           \    +        +---------+  ITHP
    !                                |      /4           2
    !                              \ |  /
    !          -+-----+------+-------#--------+---------+----------+
    !                              / |  \        FREQ.
    !                                |      \4           2
    !                           /    +        +---------+  ITHP
    !                                |        |  \      |
    !                6       /8      |        |         |
    !           ITHM  +------+       +        +---------+  ITHP1
    !                 |   \  |       |       3           1
    !                 |      |       |      IFRP      IFRP1
    !          ITHM1  +------+       +
    !                5        7      |
    !
    !     To create long vector loops and to efficiently deal with the
    !     closed nature of the directional space, the relative counters
    !     above are replaced by complete addresses stored in 32 arrays
    !     (see section 3 and INSNL1). The interaction are furthermore
    !     calucated for an extended spectrum, making it unnecessary to
    !     introduce extra weight factors for low and high frequencies.
    !     Therefore low and high frequencies are added to the local
    !     (auxiliary) spectrum as illustraed below.
    !
    !
    !              ^  +---+---------------------+---------+- NTH
    !              |  |   :                     :         |
    !                 |   :                     :         |
    !              d  | 2 :  original spectrum  :    1    |
    !              i  |   :                     :         |
    !              r  |   :                     :         |
    !                 +---+---------------------+---------+-  1
    !                            Frequencies -->     ^
    !         IFR =   0   1                    NFR   |  NFRHGH
    !                                                |
    !                                             NFRCHG
    !
    !     where : 1 : Extra tail added beyond NFR
    !             2 : Empty bins at low frequencies
    !
    !             NFRHGH = NFR + IFRP1 - IFRM1
    !             NFRCHG = NFR - IFRM1
    !
    !     All counters and arrays are set in INSNL1. See also section 3
    !     and section 8.
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action spectrum A(ISP) as a function of
    !                         direction (rad)  and wavenumber.
    !       CG      R.A.  I   Group velocities (dimension NK).
    !       KDMEAN  Real  I   Mean relative depth.
    !       S       R.A.  O   Source term.                           *)
    !       D       R.A.  O   Diagonal term of derivative.           *)
    !     ----------------------------------------------------------------
    !                             *) 1-D array with dimension NTH*NK
    !
    !  4. Subroutines used :
    !
    !     None.
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SRCE    Subr. W3SRCEMD Source term integration.
    !      W3EXPO    Subr.   N/A    Point output post-processor.
    !      GXEXPO    Subr.   N/A    GrADS point output post-processor.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !       None.
    !
    !  7. Remarks :
    !
    !     The source term and its diagonal are computed by the C++ routine
    !     W3SNL1_CPP (NL1_ww3.cpp, declared in NL1_ww3.h), which carries out
    !     the steps listed in section 8.
    !
    !  8. Structure :
    !
    !     -------------------------------------------
    !      1.  Calculate proportionality constant.
    !      2.  Prepare auxiliary spectrum
    !      3.  Calculate (unfolded) interactions
    !        a Energy at interacting bins
    !        b Contribution to interactions
    !        c Fold interactions to side angles
    !      4.  Put source and diagonal term together
    !     -------------------------------------------
    !     Steps 1-4 are carried out in C++.
    !
    !  9. Switches :
    !
    !     None.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    !/
    USE CONSTANTS, ONLY: TPIINV
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, SIG, FACHFE,                &
         KDCON, KDMN, SNLC1, SNLS1, SNLS2, SNLS3
    USE W3ADATMD, ONLY: NFRHGH, NSPECX, NSPECY,                  &
         IP11, IP12, IP13, IP14, IM11, IM12, IM13, IM14,   &
         IP21, IP22, IP23, IP24, IM21, IM22, IM23, IM24,   &
         IC11, IC12, IC21, IC22, IC31, IC32, IC41, IC42,   &
         IC51, IC52, IC61, IC62, IC71, IC72, IC81, IC82,   &
         DAL1, DAL2, DAL3, AF11,                           &
         AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8,   &
         SWG1, SWG2, SWG3, SWG4, SWG5, SWG6, SWG7, SWG8
    USE, INTRINSIC :: ISO_C_BINDING
    !
    IMPLICIT NONE
    !
    INTERFACE
      SUBROUTINE W3SNL1_CPP(A, CG, KDMEAN, S, D, NK, NTH, NSPEC, NFRHGH, NSPECX, NSPECY, &
                            SIG, FACHFE, SNLC1, SNLS1, SNLS2, SNLS3, KDCON, KDMN, TPIINV, &
                            IP11, IP12, IP13, IP14, IM11, IM12, IM13, IM14, &
                            IP21, IP22, IP23, IP24, IM21, IM22, IM23, IM24, &
                            IC11, IC12, IC21, IC22, IC31, IC32, IC41, IC42, &
                            IC51, IC52, IC61, IC62, IC71, IC72, IC81, IC82, &
                            DAL1, DAL2, DAL3, AF11, &
                            AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8, &
                            SWG1, SWG2, SWG3, SWG4, SWG5, SWG6, SWG7, SWG8) BIND(C, name="w3snl1_cpp")
        USE, INTRINSIC :: ISO_C_BINDING
        INTEGER(C_INT), VALUE, INTENT(IN) :: NK, NTH, NSPEC, NFRHGH, NSPECX, NSPECY
        REAL(C_FLOAT), VALUE, INTENT(IN) :: KDMEAN, FACHFE, SNLC1, SNLS1, SNLS2, SNLS3, KDCON, KDMN, TPIINV
        REAL(C_FLOAT), VALUE, INTENT(IN) :: DAL1, DAL2, DAL3
        REAL(C_FLOAT), VALUE, INTENT(IN) :: AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8
        REAL(C_FLOAT), VALUE, INTENT(IN) :: SWG1, SWG2, SWG3, SWG4, SWG5, SWG6, SWG7, SWG8
        REAL(C_FLOAT), INTENT(IN) :: A(NSPEC), CG(NK), SIG(NK), AF11(NSPECX)
        INTEGER(C_INT), INTENT(IN) :: IP11(NSPECX), IP12(NSPECX), IP13(NSPECX), IP14(NSPECX)
        INTEGER(C_INT), INTENT(IN) :: IM11(NSPECX), IM12(NSPECX), IM13(NSPECX), IM14(NSPECX)
        INTEGER(C_INT), INTENT(IN) :: IP21(NSPECX), IP22(NSPECX), IP23(NSPECX), IP24(NSPECX)
        INTEGER(C_INT), INTENT(IN) :: IM21(NSPECX), IM22(NSPECX), IM23(NSPECX), IM24(NSPECX)
        INTEGER(C_INT), INTENT(IN) :: IC11(NSPEC), IC12(NSPEC), IC21(NSPEC), IC22(NSPEC)
        INTEGER(C_INT), INTENT(IN) :: IC31(NSPEC), IC32(NSPEC), IC41(NSPEC), IC42(NSPEC)
        INTEGER(C_INT), INTENT(IN) :: IC51(NSPEC), IC52(NSPEC), IC61(NSPEC), IC62(NSPEC)
        INTEGER(C_INT), INTENT(IN) :: IC71(NSPEC), IC72(NSPEC), IC81(NSPEC), IC82(NSPEC)
        REAL(C_FLOAT), INTENT(OUT) :: S(NSPEC), D(NSPEC)
      END SUBROUTINE W3SNL1_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)        :: A(NSPEC), CG(NK), KDMEAN
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! initialisations
    !
    ! 1.-4. Source and diagonal terms via C++ ----------------------------- *
    !
    ! SIG(1:NK) is passed as SIG is dimensioned 0:NK+1.
    !
    CALL W3SNL1_CPP(A, CG, REAL(KDMEAN, C_FLOAT), S, D, INT(NK, C_INT), INT(NTH, C_INT), &
                    INT(NSPEC, C_INT), INT(NFRHGH, C_INT), INT(NSPECX, C_INT), INT(NSPECY, C_INT), &
                    SIG(1:NK), REAL(FACHFE, C_FLOAT), REAL(SNLC1, C_FLOAT), REAL(SNLS1, C_FLOAT), &
                    REAL(SNLS2, C_FLOAT), REAL(SNLS3, C_FLOAT), REAL(KDCON, C_FLOAT), &
                    REAL(KDMN, C_FLOAT), REAL(TPIINV, C_FLOAT), &
                    IP11, IP12, IP13, IP14, IM11, IM12, IM13, IM14, &
                    IP21, IP22, IP23, IP24, IM21, IM22, IM23, IM24, &
                    IC11, IC12, IC21, IC22, IC31, IC32, IC41, IC42, &
                    IC51, IC52, IC61, IC62, IC71, IC72, IC81, IC82, &
                    REAL(DAL1, C_FLOAT), REAL(DAL2, C_FLOAT), REAL(DAL3, C_FLOAT), AF11, &
                    REAL(AWG1, C_FLOAT), REAL(AWG2, C_FLOAT), REAL(AWG3, C_FLOAT), REAL(AWG4, C_FLOAT), &
                    REAL(AWG5, C_FLOAT), REAL(AWG6, C_FLOAT), REAL(AWG7, C_FLOAT), REAL(AWG8, C_FLOAT), &
                    REAL(SWG1, C_FLOAT), REAL(SWG2, C_FLOAT), REAL(SWG3, C_FLOAT), REAL(SWG4, C_FLOAT), &
                    REAL(SWG5, C_FLOAT), REAL(SWG6, C_FLOAT), REAL(SWG7, C_FLOAT), REAL(SWG8, C_FLOAT))
    !
    RETURN
    !/
    !/ End of W3SNL1 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SNL1
!/ ------------------------------------------------------------------- /
!>
!> @brief Preprocessing for nonlinear interactions (weights).
!>
!> @param[in] IMOD  Model number.
!>
!> @author H. L. Tolman
!> @date   24-Dec-2004
!>
  SUBROUTINE INSNL1 ( IMOD )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         24-Dec-2004 |
    !/                  +-----------------------------------+
    !/
    !/    19-Oct-1998 : Final FORTRAN 77                    ( version 1.18 )
    !/    04-Feb-2000 : Upgrade to FORTRAN 90               ( version 2.00 )
    !/    09-May-2002 : Switch clean up.                    ( version 2.21 )
    !/    24-Dec-2004 : Multiple grid version.              ( version 3.06 )
    !/
    !  1. Purpose :
    !
    !     Preprocessing for nonlinear interactions (weights).
    !
    !  2. Method :
    !
    !     See W3SNL1.
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       IMOD    Int.  I   Model number.
    !     ----------------------------------------------------------------
    !
    !     Local variables
    !     ----------------------------------------------------------------
    !       ITHxn   Real  Directional indices.                 (relative)
    !       IFRxn   Real  Frequency indices.                   (relative)
    !       IT1     R.A.  Directional indices.                      (1-D)
    !       IFn     R.A.  Frequency indices.                        (1-D)
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !     None.
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3IOGR    Subr. W3IOGRMD Model definition file processing.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !     - Check on array dimensions for local arrays in W3SNL.
    !
    !  7. Remarks :
    !
    !     - No testing of IMOD ir resetting of pointers.
    !     - The calculations are carried out by the C++ routines
    !       INSNL1_RANGES_CPP (array sizes) and INSNL1_CPP (addresses,
    !       scaling array and weights) in NL1_ww3.cpp (declared in
    !       NL1_ww3.h). The arrays are allocated here, between the
    !       two calls. The local variables of section 3 are local to the
    !       C++ routines.
    !
    !  8. Structure :
    !
    !     - See source code.
    !       1.-5. Internal angles, weights, indices and range (C++).
    !       6.    Allocate arrays or check array sizes (Fortran).
    !       7.-9. Addresses, scaling array, weights (C++).
    !
    !  9. Switches :
    !
    !     None.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: TPIINV
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, DTH, XFR, SIG, LAM
    USE W3ADATMD, ONLY: W3DMNL
    USE W3ADATMD, ONLY: NFR, NFRHGH, NFRCHG, NSPECX, NSPECY,        &
         IP11, IP12, IP13, IP14, IM11, IM12, IM13, IM14,   &
         IP21, IP22, IP23, IP24, IM21, IM22, IM23, IM24,   &
         IC11, IC12, IC21, IC22, IC31, IC32, IC41, IC42,   &
         IC51, IC52, IC61, IC62, IC71, IC72, IC81, IC82,   &
         DAL1, DAL2, DAL3, AF11,                           &
         AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8,   &
         SWG1, SWG2, SWG3, SWG4, SWG5, SWG6, SWG7, SWG8
    USE W3ODATMD, ONLY: NDST, NDSE
    USE, INTRINSIC :: ISO_C_BINDING
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE INSNL1_RANGES_CPP(NK, NTH, XFR, LAM, NFRHGH, NFRCHG, NSPECY, NSPECX) &
                                   BIND(C, name="insnl1_ranges_cpp")
        USE, INTRINSIC :: ISO_C_BINDING
        INTEGER(C_INT), VALUE, INTENT(IN) :: NK, NTH
        REAL(C_FLOAT), VALUE, INTENT(IN) :: XFR, LAM
        INTEGER(C_INT), INTENT(OUT) :: NFRHGH, NFRCHG, NSPECY, NSPECX
      END SUBROUTINE INSNL1_RANGES_CPP
      !
      SUBROUTINE INSNL1_CPP(NK, NTH, DTH, XFR, LAM, TPIINV, NSPECX, SIG, &
                            DAL1, DAL2, DAL3, &
                            IP11, IP12, IP13, IP14, IM11, IM12, IM13, IM14, &
                            IP21, IP22, IP23, IP24, IM21, IM22, IM23, IM24, &
                            IC11, IC12, IC21, IC22, IC31, IC32, IC41, IC42, &
                            IC51, IC52, IC61, IC62, IC71, IC72, IC81, IC82, &
                            AF11, &
                            AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8, &
                            SWG1, SWG2, SWG3, SWG4, SWG5, SWG6, SWG7, SWG8) BIND(C, name="insnl1_cpp")
        USE, INTRINSIC :: ISO_C_BINDING
        INTEGER(C_INT), VALUE, INTENT(IN) :: NK, NTH, NSPECX
        REAL(C_FLOAT), VALUE, INTENT(IN) :: DTH, XFR, LAM, TPIINV
        REAL(C_FLOAT), INTENT(IN) :: SIG(NK)
        REAL(C_FLOAT), INTENT(OUT) :: DAL1, DAL2, DAL3
        INTEGER(C_INT), INTENT(OUT) :: IP11(NSPECX), IP12(NSPECX), IP13(NSPECX), IP14(NSPECX)
        INTEGER(C_INT), INTENT(OUT) :: IM11(NSPECX), IM12(NSPECX), IM13(NSPECX), IM14(NSPECX)
        INTEGER(C_INT), INTENT(OUT) :: IP21(NSPECX), IP22(NSPECX), IP23(NSPECX), IP24(NSPECX)
        INTEGER(C_INT), INTENT(OUT) :: IM21(NSPECX), IM22(NSPECX), IM23(NSPECX), IM24(NSPECX)
        INTEGER(C_INT), INTENT(OUT) :: IC11(NK*NTH), IC12(NK*NTH), IC21(NK*NTH), IC22(NK*NTH)
        INTEGER(C_INT), INTENT(OUT) :: IC31(NK*NTH), IC32(NK*NTH), IC41(NK*NTH), IC42(NK*NTH)
        INTEGER(C_INT), INTENT(OUT) :: IC51(NK*NTH), IC52(NK*NTH), IC61(NK*NTH), IC62(NK*NTH)
        INTEGER(C_INT), INTENT(OUT) :: IC71(NK*NTH), IC72(NK*NTH), IC81(NK*NTH), IC82(NK*NTH)
        REAL(C_FLOAT), INTENT(OUT) :: AF11(NSPECX)
        REAL(C_FLOAT), INTENT(OUT) :: AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8
        REAL(C_FLOAT), INTENT(OUT) :: SWG1, SWG2, SWG3, SWG4, SWG5, SWG6, SWG7, SWG8
      END SUBROUTINE INSNL1_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    INTEGER, INTENT(IN)     :: IMOD
    !/
    !/ ------------------------------------------------------------------- /
    !/
    NFR     = NK
    !
    ! 1.-5. Internal angles, weights, indices and range of calculations
    !       (C++). Here only the array sizes are obtained.
    !
    CALL INSNL1_RANGES_CPP(INT(NK, C_INT), INT(NTH, C_INT), REAL(XFR, C_FLOAT), &
                           REAL(LAM, C_FLOAT), NFRHGH, NFRCHG, NSPECY, NSPECX)
    !
    ! 6.  Allocate arrays or check array sizes
    !
    CALL W3DMNL ( IMOD, NDSE, NDST, NSPEC, NSPECX )
    !
    ! 7.-9. Addresses, scaling array (f**11) and interpolation weights
    !       via C++. SIG(1:NK) is passed as SIG is dimensioned 0:NK+1.
    !
    CALL INSNL1_CPP(INT(NK, C_INT), INT(NTH, C_INT), REAL(DTH, C_FLOAT), REAL(XFR, C_FLOAT), &
                    REAL(LAM, C_FLOAT), REAL(TPIINV, C_FLOAT), INT(NSPECX, C_INT), SIG(1:NK), &
                    DAL1, DAL2, DAL3, &
                    IP11, IP12, IP13, IP14, IM11, IM12, IM13, IM14, &
                    IP21, IP22, IP23, IP24, IM21, IM22, IM23, IM24, &
                    IC11, IC12, IC21, IC22, IC31, IC32, IC41, IC42, &
                    IC51, IC52, IC61, IC62, IC71, IC72, IC81, IC82, &
                    AF11, &
                    AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8, &
                    SWG1, SWG2, SWG3, SWG4, SWG5, SWG6, SWG7, SWG8)
    !
    RETURN
    !/
    !/ End of INSNL1 ----------------------------------------------------- /
    !/
  END SUBROUTINE INSNL1

  !/
  !/ End of module W3SNL1MD -------------------------------------------- /
  !/
END MODULE W3SNL1MD
