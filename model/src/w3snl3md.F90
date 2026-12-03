!> @file
!> @brief Generalized and optimized multiple DIA implementation.
!>
!> @author H. L. Tolman
!> @date   13-Jul-2012
!>


#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Generalized and optimized multiple DIA implementation.
!>
!> @details Expressions in terms of original F(f,theta) spectrum.
!>
!> @author H. L. Tolman
!> @date   13-Jul-2012
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3SNL3MD
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH-III           NOAA/NCEP |
  !/                  |           H. L. Tolman            |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         13-Jul-2012 |
  !/                  +-----------------------------------+
  !/
  !/    21-Jul-2008 : Origination as NLX option.          ( version 3.13 )
  !/    03-Jan-2009 : Bug fixes INSNLX.                   ( version 3.13 )
  !/                  See remarks section for module.
  !/    25-Aug-2009 : Conversion to F(f,theta) form.      ( version 3.13 )
  !/    13-Nov-2009 : Bug fix DELTH in initialization.    ( version 3.13 )
  !/    01-Dec-2009 : Bug fix frequency filtering.        ( version 3.13 )
  !/    13-Aug-2010 : Move to NL3.                        ( version 3.15 )
  !/    13-Jul-2012 : Moved from version 3.15 to 4.08.    ( version 4.08 )
  !/    04-Jul-2025 : Remove labelled statements          ( version X.XX )
  !/    03-Dec-2026 : W3SNL3 computed in C++ (NL3_ww3.cpp) ( version X.XX )
  !/    03-Dec-2026 : INSNL3 computed in C++ (NL3_ww3.cpp) ( version X.XX )
  !/
  !/    Copyright 2008-2012 National Weather Service (NWS),
  !/       National Oceanic and Atmospheric Administration.  All rights
  !/       reserved.  WAVEWATCH III is a trademark of the NWS.
  !/       No unauthorized use without permission.
  !/
  !
  !  1. Purpose :
  !
  !     Generalized and optimized multiple DIA implementation.
  !     Expressions in terms of original F(f,theta) spectrum.
  !
  !  2. Variables and types :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      NKD       I.P.  Private  Number of nondimensional depths in
  !                               storage array.
  !      KDMIN     R.P.  Private  Minimum relative depth in table.
  !      KDMAX     R.P.  Private  Maximum relative depth in table.
  !      LAMMAX    R.P.  Public   Maximum value for lambda or mu.
  !      DELTHM    R.P.  Public   Maximum angle gap (degree).
  !      SITMIN    Real  Private  Minimum nondimensional radian
  !                               frequency in table.
  !      XSIT      Real  Private  Corresponding increment factor.
  !     ----------------------------------------------------------------
  !
  !     See W3SNL3 and INSNL3 for documentation of variables in W3GDATMD
  !     as used here.
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SNL3    Subr. Public   Multiple DIA for arbitrary depth.
  !      INSNL3    Subr. Public   Corresponding initialization routine.
  !      INSNL3_ERROR
  !                Subr. INSNL3   Error message and program abort.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !      Name      Type  Module   Description
  !     ----------------------------------------------------------------
  !      EXTCDE    Subr. W2SERVMD Program abort.
  !      WAVNU1    Subr. W3DISPMD Solve dispersion relation.
  !      WAVNU3    Subr. W3DISPMD Solve dispersion relation (PDLIB).
  !      w3snl3_cpp, insnl3_sizes_cpp, insnl3_cpp
  !                Subr. C++      Computations (NL3_ww3.cpp).
  !     ----------------------------------------------------------------
  !
  !  5. Remarks :
  !
  !     - Filtering techniques for computation of quadruplet spectral
  !       values and distribution in spectral space have been tested
  !       but were not found worth the large coding effort involved.
  !     - WAVNU1 is used in W3SNL3  for consistency with spectral grid
  !       description.
  !     - The computation of W3SNL3, with the former embedded routines
  !       EXPAND and EXPND2, is done in C++ (W3SNL3_CPP, NL3_ww3.cpp,
  !       declared in NL3_ww3.h) since 03-Dec-2026. The possible bugs
  !       kept there are documented in NL3_ww3.cpp and in W3SNL3.
  !     - WAVNU2 is used in INSNL3  for accuracy in the computation of
  !       the layout of the quadruplets (higher computational cost is
  !       not an issue with initialization routine).
  !     - The computation of INSNL3, with the former embedded functions
  !       MINLAM and MAXLAM and the dispersion relation WAVNU2 (as a
  !       local C++ translation), is done in C++ (INSNL3_SIZES_CPP and
  !       INSNL3_CPP, NL3_ww3.cpp) since 03-Dec-2026. The arrays are
  !       still allocated per grid in INSNL3, between the two calls.
  !     - For large lambda or mu the original maximum kd = 10. still
  !       leads to significantly different quadruplet layout in
  !       secion 3. To remedy this, the orriginal settings of the
  !       lookup tables
  !
  !     INTEGER, PRIVATE, PARAMETER :: NKD = 250
  !     REAL, PRIVATE, PARAMETER    :: KDMIN = 0.025 ,  KDMAX = 10.
  !
  !       was reset to
  !
  !     INTEGER, PRIVATE, PARAMETER :: NKD = 275
  !     REAL, PRIVATE, PARAMETER    :: KDMIN = 0.025 ,  KDMAX = 20.
  !
  !       for the bug fix of 03-Jan-2009. Note that with this, the
  !       estimate of NTHMAX in INSNL3 also is needed to guarantee
  !       consistent NTHMAX and NTHM2 for any lambda and mu.
  !
  !  6. Switches :
  !
  !     None (the S and T switch code of INSNL3 is removed with the
  !     conversion to C++; W3SNL3 had none).
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  INTEGER, PRIVATE, PARAMETER :: NKD = 275
  REAL, PRIVATE, PARAMETER    :: KDMIN = 0.025 ,  KDMAX = 20.
  REAL, PUBLIC, PARAMETER     :: LAMMAX = 0.49999
  REAL, PUBLIC, PARAMETER     :: DELTHM = 90.
  !
  REAL, PRIVATE               :: SITMIN, XSIT
  !
  !  Dimensions, settings and constants for the C++ computation of W3SNL3
  !  (structure Nl3Grid in NL3_ww3.h)
  !
  TYPE, BIND(C) :: NL3_GRID
    INTEGER(C_INT) :: NFR, NTH, NFRMIN, NFRMAX, NFRCUT, NTHMAX, NTHEXP, &
         NSPMIN, NSPMAX, NSPMX2, NQA, NKD
    REAL(C_FLOAT)  :: FACHFE, FACTI1, FACTI2, SNLMSC, SNLNSC, SNLSFD,  &
         SNLSFS, SITMIN, XSIT, GRAV, TPI, TPIINV, TPI11
  END TYPE NL3_GRID
  !
  !  Settings, dimensions and errors of the C++ computation of INSNL3
  !  (structures Nl3Setup, Nl3Sizes and Nl3Error in NL3_ww3.h)
  !
  TYPE, BIND(C) :: NL3_SETUP
    INTEGER(C_INT) :: NFR, NTH, SNLNQ, NKD
    REAL(C_FLOAT)  :: DTH, XFR, KDMIN, KDMAX, LAMMAX, DELTHM, GRAV,    &
         DERA, TPIINV
  END TYPE NL3_SETUP
  !
  TYPE, BIND(C) :: NL3_SIZES
    INTEGER(C_INT) :: NFRMIN, NFRMAX, NFRCUT, NTHMAX, NTHEXP, NSPMIN,  &
         NSPMAX, NSPMX2, NQA
    REAL(C_FLOAT)  :: SITMIN, XSIT
  END TYPE NL3_SIZES
  !
  TYPE, BIND(C) :: NL3_ERROR
    INTEGER(C_INT) :: CODE, IVALUES(2)
    REAL(C_FLOAT)  :: RVALUES(5)
  END TYPE NL3_ERROR
  !
  PUBLIC
  PRIVATE :: NL3_GRID, NL3_SETUP, NL3_SIZES, NL3_ERROR
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /

  !>
  !> @brief Multiple Discrete Interaction Parameterization for arbitrary
  !>  depths with generalized quadruplet layout.
  !>
  !> @details This is a direct implementation of the Discrete Interaction
  !>  Paramterization (DIA) with multiple representative quadruplets
  !>  (MDIA) for arbitrary water depths.
  !>
  !>  The outer loop of the code is over quadruplet realizations,
  !>  which implies two realizations for a conventional quadruplet
  !>  definitions and four for extended definitions (with rescaling
  !>  of the contants for consistency). Within this loop the compu-
  !>  tations are performed in two stages. First, interactions
  !>  contributions are computed for the entire spectral space,
  !>  second all contributions are combined into the actual inter-
  !>  actions and diagonal contributions.
  !>
  !>  Arbitrary depths are addressed by generating a lookup table
  !>  for the relative depth. These tables are used for each discrete
  !>  frequency separately. Efficient memory usages requires relative
  !>  addressing to reduce the size of the lookup tables. To use this
  !>  the spectral space is expanded to higher and lower frequencies
  !>  as well as directional space is expanded/volded. This is done
  !>  for the input (pseudo-) spectrum (action spectrum devided by the
  !>  wavenumber) to determine spectral densities at the quadruplet
  !>  components, and the spectral space describing individual contri-
  !>  butions before they are combined into the actual interactions.
  !>
  !> @param[in]  A       Action spectrum A(ITH,IK) as a function of
  !>                     direction (rad)  and wavenumber.
  !> @param[in]  CG      Group velocities (dimension NK).
  !> @param[in]  WN      Wavenumbers (dimension NK).
  !> @param[in]  DEPTH   Water depth in meters.
  !> @param[out] S       Source term.
  !> @param[out] D       Diagonal term of derivative.
  !>
  !> @author H. L. Tolman
  !> @date   01-Dec-2009
  !>
  SUBROUTINE W3SNL3 (  A, CG, WN, DEPTH, S, D )
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH-III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         01-Dec-2009 |
    !/                  +-----------------------------------+
    !/
    !/    21-Jul-2008 : Origination as NLX option.          ( version 3.13 )
    !/    25-Aug-2009 : Conversion to F(f,theta) form.      ( version 3.13 )
    !/    01-Dec-2009 : Bug fix frequency filtering.        ( version 3.13 )
    !/    03-Dec-2026 : Computation in C++ (NL3_ww3.cpp)    ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Multiple Discrete Interaction Parameterization for arbitrary
    !     depths with generalized quadruplet layout.
    !
    !  2. Method :
    !
    !     This is a direct implementation of the Discrete Interaction
    !     Paramterization (DIA) with multiple representative quadruplets
    !     (MDIA) for arbitrary water depths.
    !
    !     The outer loop of the code is over quadruplet realizations,
    !     which implies two realizations for a conventional quadruplet
    !     definitions and four for extended definitions (with rescaling
    !     of the contants for consistency). Within this loop the compu-
    !     tations are performed in two stages. First, interactions
    !     contributions are computed for the entire spectral space,
    !     second all contributions are combined into the actual inter-
    !     actions and diagonal contributions.
    !
    !     Arbitrary depths are addressed by generating a lookup table
    !     for the relative depth. These tables are used for each discrete
    !     frequency separately. Efficient memory usages requires relative
    !     addressing to reduce the size of the lookup tables. To use this
    !     the spectral space is expanded to higher and lower frequencies
    !     as well as directional space is expanded/volded. This is done
    !     for the input (pseudo-) spectrum (action spectrum devided by the
    !     wavenumber) to determine spectral densities at the quadruplet
    !     components, and the spectral space describing individual contri-
    !     butions before they are combined into the actual interactions.
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action spectrum A(ITH,IK) as a function of
    !                         direction (rad)  and wavenumber.
    !       CG      R.A.  I   Group velocities (dimension NK).
    !       WN      R.A.  I   Wavenumbers (dimension NK).
    !       DEPTH   Real  I   Water depth in meters.
    !       S       R.A.  O   Source term.
    !       D       R.A.  O   Diagonal term of derivative.
    !     ----------------------------------------------------------------
    !
    !     Variables describing the expanded frequency space from the
    !     dynamic storage in w3gdatmd.
    !
    !      Name      Type  Scope    Description
    !     ----------------------------------------------------------------
    !      NFR       Int.  Public   Number of frequencies or wavenumbers
    !                               in discrete spectral space (NFR=>NK).
    !      NFRMIN    Int.  Public   Minimum discrete frequency in the
    !                               expanded frequency space.
    !      NFRMAX    Int.  Public   Idem maximum for first part.
    !      NFRCUT    Int.  Public   Idem maximum for second part.
    !      NTHMAX    Int.  Public   Extension of directional space.
    !      NTHEXP    Int   Public   Number of bins in extended dir. space.
    !      NSPMIN, NSPMAX, NSPMX2
    !                Int.  Public   1D spectral space range.
    !      FRQ       R.A.  Public   Expanded frequency range (Hz).
    !      XSI       R.A.  Public   Expanded frequency range (rad/s).
    !     ----------------------------------------------------------------
    !
    !     Variables describing lookup tables.
    !
    !      Name      Type  Scope    Description
    !     ----------------------------------------------------------------
    !      NQA       Int.  Public   Number of actual quadruplets.
    !      QST1      I.A.  Public   Spectral offsets for compuation of
    !                               quadruplet spectral desnities.
    !      QST2      R.A.  Public   Idem weights.
    !      QST3      R.A.  Public   Norm. factors in product term and
    !                               in diagonal strength.
    !      QST4      I.A.  Public   Spectral offsets for combining of
    !                               interactions and diagonal.
    !      QST5      R.A.  Public   Idem weights for interactions.
    !      QST6      R.A.  Public   Idem weights for diagonal.
    !     ----------------------------------------------------------------
    !
    !     Variables describing model setup.
    !
    !      Name      Type  Scope    Description
    !     ----------------------------------------------------------------
    !      SNLMSC    Real  Public   Tuning power 'deep' scaling.
    !      SNLNSC    Real  Public   Tuning power 'shallow' scaling.
    !      SNLSFD    Real  Public   'Deep' nondimensional filer freq.
    !      SNLSFS    Real  Public   'Shallow' nondimensional filer freq.
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      WAVNU1    Subr. W3DISPMD Dispersion relation (lookup table).
    !      WAVNU3    Subr. W3DISPMD Dispersion relation (PDLIB switch).
    !      W3SNL3_CPP
    !                Subr. C++      Computation (NL3_ww3.cpp).
    !     ----------------------------------------------------------------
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
    !     None.
    !
    !  7. Remarks :
    !
    !     - Note that this code uses explicit unroling of potential loop
    !       structures for optimization purposes.
    !     - Normalization with respect to the number of quadruplets is
    !       included in the proportionality constant.
    !     - Note that the outer loop in the routine considers one actual
    !       quadruplet realization per loop cycle. For the traditional
    !       quadruplet layout two realizations occure, for the expanded
    !       four realizations occur. For consistency, strength of a
    !       traditional layout is therefore doubled.
    !     - 1D representation is used of 2D spectral space for optimization
    !       purposes.
    !     - Contributions are first computed in the convetional spectral
    !       space and are then expancded "in place" into the expanded
    !       spectral space in EXPND2.
    !     - Since 03-Dec-2026 the computation is done in C++ (W3SNL3_CPP,
    !       NL3_ww3.cpp, declared in NL3_ww3.h), including the former
    !       embedded routines EXPAND and EXPND2. The wavenumbers and group
    !       velocities of the extended frequencies are computed here with
    !       WAVNU1 (WAVNU3 with the PDLIB switch), as before. The S switch
    !       code is removed, as for the other converted source terms.
    !     - Possible bug (kept, see NL3_ww3.cpp): the conversion of the
    !       source term back to wave action (section 5) uses the frequency
    !       range IF2MIN to IF2MAX of the last quadruplet realization only,
    !       so that with several quadruplets with different frequency
    !       ranges part of the source term is not converted. No effect for
    !       the default single quadruplet.
    !     - Possible bug (kept): EXPND2 was called with the same array as
    !       input and output (not allowed by the Fortran standard); it
    !       worked because EXPND2 copied the input first.
    !     - Possible bug (reproducibility): the results of the former
    !       Fortran code depended on the vectorization by gfortran, which
    !       used the vector powf of glibc (libmvec) for blocks of
    !       frequencies in the loop of SCALE1 and SCALE2 (section 1.c), and
    !       the scalar powf for the other frequencies. The C++ code uses the
    !       scalar powf throughout; it is bitwise identical to the former
    !       Fortran code compiled with -fno-tree-vectorize (see NL3_ww3.cpp).
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     !/PDLIB  Use WAVNU3 instead of WAVNU1 for the extended
    !              frequencies.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV, TPI, TPIINV
    USE W3GDATMD, ONLY: NFR => NK, NTH, FACHFE, FACTI1, FACTI2,     &
         NFRMIN, NFRMAX, NFRCUT, NTHMAX, NTHEXP,     &
         NSPMIN, NSPMAX, NSPMX2, XSI, NQA,           &
         QST1, QST2, QST3, QST4, QST5, QST6, SNLMSC, &
         SNLNSC, SNLSFD, SNLSFS
    !
    USE W3DISPMD, ONLY: WAVNU1, WAVNU3
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      SUBROUTINE W3SNL3_CPP ( A, XWN, XCG, DEPTH, GRID, QST1, QST2,  &
           QST3, QST4, QST5, QST6, XSI, S, D )                        &
           BIND(C, NAME='w3snl3_cpp')
        IMPORT :: C_INT, C_FLOAT, NL3_GRID
        REAL(C_FLOAT), INTENT(IN)         :: A(*), XWN(*), XCG(*),   &
             QST2(*), QST3(*), QST5(*), QST6(*), XSI(*)
        INTEGER(C_INT), INTENT(IN)        :: QST1(*), QST4(*)
        REAL(C_FLOAT), VALUE, INTENT(IN)  :: DEPTH
        TYPE(NL3_GRID), INTENT(IN)        :: GRID
        REAL(C_FLOAT), INTENT(OUT)        :: S(*), D(*)
      END SUBROUTINE W3SNL3_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    !/
    REAL, INTENT(IN)   :: A(NTH,NFR), CG(NFR), WN(NFR), DEPTH
    REAL, INTENT(OUT)  :: S(NTH,NFR), D(NTH,NFR)
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER            :: IFR
    REAL               :: XWN(NFRMAX), XCG(NFRMAX)
    TYPE(NL3_GRID)     :: GRID
    !
    ! (2 pi)**11 folded by the compiler, as in the original expressions
    ! TPI**11 of section 1.c
    !
    REAL, PARAMETER    :: TPI11 = TPI**11
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.  Initialization ------------------------------------------------- *
    ! 1.a Extended frequency range
    !
    XWN(1:NFR) = WN
    XCG(1:NFR) = CG
    !
    DO IFR = NFR+1, NFRMAX
#ifdef W3_PDLIB
      CALL WAVNU3(XSI(IFR), DEPTH, XWN(IFR), XCG(IFR))
#else
      CALL WAVNU1(XSI(IFR), DEPTH, XWN(IFR), XCG(IFR))
#endif
    END DO
    !
    ! 1.b Dimensions, settings and constants
    !
    GRID%NFR    = NFR
    GRID%NTH    = NTH
    GRID%NFRMIN = NFRMIN
    GRID%NFRMAX = NFRMAX
    GRID%NFRCUT = NFRCUT
    GRID%NTHMAX = NTHMAX
    GRID%NTHEXP = NTHEXP
    GRID%NSPMIN = NSPMIN
    GRID%NSPMAX = NSPMAX
    GRID%NSPMX2 = NSPMX2
    GRID%NQA    = NQA
    GRID%NKD    = NKD
    GRID%FACHFE = FACHFE
    GRID%FACTI1 = FACTI1
    GRID%FACTI2 = FACTI2
    GRID%SNLMSC = SNLMSC
    GRID%SNLNSC = SNLNSC
    GRID%SNLSFD = SNLSFD
    GRID%SNLSFS = SNLSFS
    GRID%SITMIN = SITMIN
    GRID%XSIT   = XSIT
    GRID%GRAV   = GRAV
    GRID%TPI    = TPI
    GRID%TPIINV = TPIINV
    GRID%TPI11  = TPI11
    !
    ! 2.  Expanded pseudo spectrum, interactions and diagonal term in ---- *
    !     C++ (sections 1.b to 5 of the former code)
    !
    CALL W3SNL3_CPP ( A, XWN, XCG, DEPTH, GRID, QST1, QST2, QST3,    &
         QST4, QST5, QST6, XSI, S, D )
    !
    RETURN
    !/
    !/ End of W3SNL3 ----------------------------------------------------- /
    !/
  END SUBROUTINE W3SNL3
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief Initialization for generalized multiple DIA routine.
  !>
  !> @details Fill storage arrays as described in the main subroutine
  !>  with interpolation, model and distribution data. The computation
  !>  is done in C++ (INSNL3_SIZES_CPP and INSNL3_CPP, NL3_ww3.cpp);
  !>  the arrays are allocated here, between the two calls.
  !>
  !> @author H. L. Tolman
  !> @date   03-Dec-2026
  !>
  SUBROUTINE INSNL3
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH-III           NOAA/NCEP |
    !/                  |           H. L. Tolman            |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         03-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    21-Jul-2008 : Origination as NLX option.          ( version 3.13 )
    !/    03-Jan-2009 : Bug fixes NTHMAX and NTHMX2.        ( version 3.13 )
    !/    21-Aug-2009 : Conversion to F(f,theta) form.      ( version 3.13 )
    !/    13-Nov-2009 : Harden DELTH computation.           ( version 3.13 )
    !/    03-Dec-2026 : Computation in C++ (NL3_ww3.cpp).   ( version X.XX )
    !/
    !  1. Purpose :
    !
    !     Initialization for generalized multiple DIA routine.
    !
    !  2. Method :
    !
    !     Fill storage aryays as described in the main subroutine with
    !     interpolation, model and distribution data.
    !
    !  3. Parameters :
    !
    !     Variables in W3GDATMD describing model setup.
    !
    !      Name      Type  Scope    Description
    !     ----------------------------------------------------------------
    !      SNLNQ     Int.  Public   Number of quadruplet definitions.
    !      SNLL      R.A.  Public   Array with lambda for quadruplet.
    !      SNLM      R.A.  Public   Array with mu for quadruplet.
    !      SNLT      R.A.  Public   Array with Dtheta for quadruplet.
    !      SNLCD     R.A.  Public   Array with Cd for quadruplet.
    !      SNLCS     R.A.  Public   Array with Cs for quadruplet.
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      EXTCDE    Subr. W3SERVMD Program abort.
    !      insnl3_sizes_cpp
    !                Func. C++      Checks and dimensions (NL3_ww3.cpp).
    !      insnl3_cpp
    !                Func. C++      Lookup tables (NL3_ww3.cpp).
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3IOGR    Subr. W3IOGRMD Process model definiton file.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !     See error escape location.
    !
    !  8. Remarks :
    !
    !     - Allocation of arrays directly done in data structure, using
    !       IGRID and resetting pointer of aliaases.
    !     - In the 03-Jan-2009 bug fix !/T3 error output was fixed, and
    !       NTHMAX is increased by 1 to assure that NTHMX2 .LE. NTHMAX
    !       for any lambda and mu. With this, the label 810 test is
    !       changed from equality testing to .LE. testing.
    !     - Since 03-Dec-2026 the computations (sections 1 to 3 of the
    !       former code, with MINLAM, MAXLAM and the dispersion relation
    !       WAVNU2) are done in C++ (NL3_ww3.cpp): INSNL3_SIZES_CPP
    !       checks the quadruplets and gives the dimensions, the arrays
    !       are allocated here, and INSNL3_CPP fills them. The error
    !       messages are written here with the original formats. The
    !       changes and the parts kept for review are documented in
    !       NL3_ww3.cpp.
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     None (the S and T switch code is removed with the conversion
    !     to C++).
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: GRAV, DERA, TPIINV
    USE W3ODATMD, ONLY: NDSE
    USE W3GDATMD, ONLY: IGRID, MPARS, NFR => NK, NTH, DTH, XFR, SIG, &
         SNLNQ, SNLL, SNLM, SNLT, SNLCD, SNLCS,     &
         NFRMIN, NFRMAX, NFRCUT, NTHMAX, NTHEXP,    &
         NSPMIN, NSPMAX, NSPMX2, NQA, FRQ, XSI,     &
         QST1, QST2, QST3, QST4, QST5, QST6
#ifdef W3_ST4
    USE W3GDATMD, ONLY: NKDST4 => NKD
#endif
    USE W3SERVMD, ONLY: EXTCDE
    !/
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION INSNL3_SIZES_CPP ( SETUP, SNLL, SNLM, SNLT, SNLCD,     &
           SNLCS, SIZES, ERR ) BIND(C, NAME='insnl3_sizes_cpp')
        IMPORT :: C_INT, C_FLOAT, NL3_SETUP, NL3_SIZES, NL3_ERROR
        TYPE(NL3_SETUP), INTENT(IN)   :: SETUP
        REAL(C_FLOAT), INTENT(IN)     :: SNLL(*), SNLM(*), SNLT(*),   &
             SNLCD(*), SNLCS(*)
        TYPE(NL3_SIZES), INTENT(OUT)  :: SIZES
        TYPE(NL3_ERROR), INTENT(OUT)  :: ERR
        INTEGER(C_INT)                :: INSNL3_SIZES_CPP
      END FUNCTION INSNL3_SIZES_CPP
      !
      FUNCTION INSNL3_CPP ( SETUP, SNLL, SNLM, SNLT, SNLCD, SNLCS,    &
           SIG, SIZES, XSI, FRQ, QST1, QST2, QST3, QST4, QST5, QST6,  &
           ERR ) BIND(C, NAME='insnl3_cpp')
        IMPORT :: C_INT, C_FLOAT, NL3_SETUP, NL3_SIZES, NL3_ERROR
        TYPE(NL3_SETUP), INTENT(IN)   :: SETUP
        REAL(C_FLOAT), INTENT(IN)     :: SNLL(*), SNLM(*), SNLT(*),   &
             SNLCD(*), SNLCS(*), SIG(*)
        TYPE(NL3_SIZES), INTENT(IN)   :: SIZES
        REAL(C_FLOAT), INTENT(OUT)    :: XSI(*), FRQ(*), QST2(*),     &
             QST3(*), QST5(*), QST6(*)
        INTEGER(C_INT), INTENT(OUT)   :: QST1(*), QST4(*)
        TYPE(NL3_ERROR), INTENT(OUT)  :: ERR
        INTEGER(C_INT)                :: INSNL3_CPP
      END FUNCTION INSNL3_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
    INTEGER                 :: IERR, NKDTAB
    TYPE(NL3_SETUP)         :: SETUP
    TYPE(NL3_SIZES)         :: SIZES
    TYPE(NL3_ERROR)         :: ERR
    !/
    !/ ------------------------------------------------------------------- /
    !/
    ! 1.  Initialization ------------------------------------------------- *
    ! 1.a Settings and constants
    !
    ! Possible bug (documented 03-Dec-2026, kept): with the ST4 switch,
    ! the former code (USE W3GDATMD without ONLY) used NKD = 1300 of
    ! W3GDATMD (dimension of the ST4 dissipation tables) instead of
    ! NKD = 275 of this module, so that the tables have 1300 relative
    ! depths and XSIT is computed for 1300 depths, while W3SNL3 limits
    ! the index of the relative depth to 275 (kd of about 0.075 at most).
    ! This is kept here to keep the results unchanged, see NL3_ww3.cpp.
    !
#ifdef W3_ST4
    NKDTAB = NKDST4
#else
    NKDTAB = NKD
#endif
    !
    SETUP%NFR    = NFR
    SETUP%NTH    = NTH
    SETUP%SNLNQ  = SNLNQ
    SETUP%NKD    = NKDTAB
    SETUP%DTH    = DTH
    SETUP%XFR    = XFR
    SETUP%KDMIN  = KDMIN
    SETUP%KDMAX  = KDMAX
    SETUP%LAMMAX = LAMMAX
    SETUP%DELTHM = DELTHM
    SETUP%GRAV   = GRAV
    SETUP%DERA   = DERA
    SETUP%TPIINV = TPIINV
    !
    ! 1.b Checks and dimensions in C++ (sections 1 and 2 of the
    !     former code, up to the dimensions of section 2.g)
    !
    IERR   = INSNL3_SIZES_CPP ( SETUP, SNLL, SNLM, SNLT, SNLCD, SNLCS, &
         SIZES, ERR )
    IF ( IERR .NE. 0 ) CALL INSNL3_ERROR
    !
    SITMIN = SIZES%SITMIN
    XSIT   = SIZES%XSIT
    NFRMIN = SIZES%NFRMIN
    NFRMAX = SIZES%NFRMAX
    NFRCUT = SIZES%NFRCUT
    NTHMAX = SIZES%NTHMAX
    NTHEXP = SIZES%NTHEXP
    NSPMIN = SIZES%NSPMIN
    NSPMAX = SIZES%NSPMAX
    NSPMX2 = SIZES%NSPMX2
    NQA    = SIZES%NQA
    !
    ! 2.  Allocate storage ----------------------------------------------- *
    !
    ALLOCATE ( MPARS(IGRID)%SNLPS%FRQ(NFRMAX),                      &
         MPARS(IGRID)%SNLPS%XSI(NFRMAX) )
    FRQ     => MPARS(IGRID)%SNLPS%FRQ
    XSI     => MPARS(IGRID)%SNLPS%XSI
    !
    ALLOCATE ( MPARS(IGRID)%SNLPS%QST1(16,NQA,NKDTAB),              &
         MPARS(IGRID)%SNLPS%QST3(6,NQA,NKDTAB),               &
         MPARS(IGRID)%SNLPS%QST2(16,NQA,NKDTAB) )
    QST1   => MPARS(IGRID)%SNLPS%QST1
    QST2   => MPARS(IGRID)%SNLPS%QST2
    QST3   => MPARS(IGRID)%SNLPS%QST3
    !
    ALLOCATE ( MPARS(IGRID)%SNLPS%QST4(16,NQA,NKDTAB),              &
         MPARS(IGRID)%SNLPS%QST5(16,NQA,NKDTAB),              &
         MPARS(IGRID)%SNLPS%QST6(16,NQA,NKDTAB) )
    QST4   => MPARS(IGRID)%SNLPS%QST4
    QST5   => MPARS(IGRID)%SNLPS%QST5
    QST6   => MPARS(IGRID)%SNLPS%QST6
    !
    ! 3.  Expanded frequencies and lookup tables in C++ (sections 2.g --- *
    !     to 3.g of the former code)
    !
    IERR   = INSNL3_CPP ( SETUP, SNLL, SNLM, SNLT, SNLCD, SNLCS,      &
         SIG(1:NFR), SIZES, XSI, FRQ, QST1, QST2, QST3, QST4, QST5,  &
         QST6, ERR )
    IF ( IERR .NE. 0 ) CALL INSNL3_ERROR
    !
    RETURN
    !/
    !/ Embedded subroutines
    !/
  CONTAINS
    !/ ------------------------------------------------------------------- /
    !>
    !> @brief Error message and program abort for an error of the C++
    !>  computation (error labels of the former code).
    !>
    !> @author H. L. Tolman
    !> @date   03-Dec-2026
    !>
    SUBROUTINE INSNL3_ERROR
      !/
      !/    03-Dec-2026 : Origination (error escapes of the former code).
      !/
      SELECT CASE ( ERR%CODE )
      CASE ( 1000 )
        WRITE (NDSE,1000) ERR%RVALUES(1:2)
      CASE ( 1001 )
        WRITE (NDSE,1001) ERR%RVALUES(1:2)
      CASE ( 1002 )
        WRITE (NDSE,1002) ERR%RVALUES(1:5)
      CASE ( 1010 )
        WRITE (NDSE,1010) ERR%IVALUES(1:2)
      CASE ( 1011 )
        WRITE (NDSE,1011) ERR%IVALUES(1:2)
      CASE DEFAULT
        WRITE (NDSE,1099) ERR%CODE
      END SELECT
      CALL EXTCDE ( ERR%CODE )
      !
      ! Formats
      !
1000  FORMAT (/' *** WAVEWATCH-III ERROR IN INSNL3 :'/                &
           '     PARAMETER OUT OF RANGE '/                        &
           '     LAMMAX, DELTHM :', 2E12.4/)
1001  FORMAT (/' *** WAVEWATCH-III ERROR IN INSNL3 :'/                &
           '     PARAMETER OUT OF RANGE '/                        &
           '     MU, LAMBDA :', 2E12.4/)
1002  FORMAT (/' *** WAVEWATCH-III ERROR IN INSNL3 :'/                &
           '     PARAMETER OUT OF RANGE '/                        &
           '     MU, LAMBDA, TH12 :',3E12.4/                      &
           '     LAMBDA RANGE     :',2E12.4)
1010  FORMAT (/' *** WAVEWATCH-III ERROR IN INSNL3 :'/                &
           '     NTHMAX LESS THAN NTHMX2 :', 2I8/)
1011  FORMAT (/' *** WAVEWATCH-III ERROR IN INSNL3 :'/                &
           '     NQA INCONSISTENT :', 2I8/)
1099  FORMAT (/' *** WAVEWATCH-III ERROR IN INSNL3 :'/                &
           '     EXCEPTION IN C++ (MEMORY), CODE :', I8/)
      !/
    END SUBROUTINE INSNL3_ERROR
    !/
    !/ End of INSNL3 ----------------------------------------------------- /
    !/
  END SUBROUTINE INSNL3
  !/
  !/ End of module W3SNL3MD -------------------------------------------- /
  !/
END MODULE W3SNL3MD
