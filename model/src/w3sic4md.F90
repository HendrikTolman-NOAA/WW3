!> @file
!> @brief Calculate ice source term S_{ice} according to simple methods.
!>
!> @author C. Collins
!> @author E. Rogers
!> @date   21-Jan-2015
!>

#include "w3macros.h"
!/ ------------------------------------------------------------------- /
!>
!> @brief Calculate ice source term S_{ice} according to simple methods.
!>
!> @details Attenuation is a function of frequency and specified directly
!>  by the user. Example: a function is based on an exponential fit to
!>  the empirical data of Wadhams et al. (1988).
!>
!> @author C. Collins
!> @author E. Rogers
!> @date   21-Jan-2015
!>
!> @copyright Copyright 2009-2022 National Weather Service (NWS),
!>       National Oceanic and Atmospheric Administration.  All rights
!>       reserved.  WAVEWATCH III is a trademark of the NWS.
!>       No unauthorized use without permission.
!>
MODULE W3SIC4MD
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_FLOAT
  !/
  !/                  +-----------------------------------+
  !/                  | WAVEWATCH III           NOAA/NCEP |
  !/                  |           C. Collins              |
  !/                  |           E. Rogers               |
  !/                  |                        FORTRAN 90 |
  !/                  | Last update :         15-Dec-2026 |
  !/                  +-----------------------------------+
  !/
  !/    15-Dec-2026 : W3SIC4 in C++ (IC4_ww3.cpp)       ( version 4.xx )
  !/
  !/    For updates see W3SIC4 documentation.
  !/
  !  1. Purpose :
  !
  !     Calculate ice source term S_{ice} according to simple methods.
  !          Attenuation is a function of frequency and specified directly
  !          by the user. Example: a function is based on an exponential fit to
  !          the empirical data of Wadhams et al. (1988).
  !
  !  2. Variables and types :
  !
  !  3. Subroutines and functions :
  !
  !      Name      Type  Scope    Description
  !     ----------------------------------------------------------------
  !      W3SIC4    Subr. Public   ice source term.
  !     ----------------------------------------------------------------
  !
  !  4. Subroutines and functions used :
  !
  !     See subroutine documentation.
  !
  !  5. Remarks :
  !
  !     Documentation of IC4:
  !         1) Collins and Rogers, NRL Memorandum report 2017
  !         ---> "A Source Term for Wave Attenuation by Sea
  !               Ice in WAVEWATCH III® : IC4"
  !         ---> describes original IC4 methods, 1 to 6
  !         2) Rogers et al., NRL Memorandum report 2018a
  !         ---> "Forecasting and hindcasting waves in and near the
  !              marginal ice zone: wave modeling and the ONR “Sea
  !              State” Field Experiment"
  !         ---> IC4 method 7 added
  !         2) Rogers et al., NRL Memorandum report 2018b
  !         ---> "Frequency Distribution of Dissipation of Energy of
  !               Ocean Waves by Sea Ice Using Data from Wave Array 3 of
  !               the ONR “Sea State” Field Experiment"
  !         ---> New recommendations for IC4 Method 2 (polynomial fit)
  !              and IC4 Method 6 (step function via namelist)
  !
  !     Other source material :
  !        *** Wadhams et al. JGR 1988
  !        *** Meylan et al. GRL 2014
  !        *** Kohout & Meylan JGR 2008 in Horvat & Tziperman Cryo. 2015
  !        *** Kohout et al. Nature 2014
  !        *** Doble et al. GRL 2015
  !        *** Rogers et al. JGR 2016
  !        *** Meylan et al. JGR 2018
  !        *** Yu et al. JGR 2019
  !        *** Liu et al. JPO 2020
  !        *** Rogers et al. CRST 2021 (RMK2021)
  !        *** Rogers et al. tech. rep. 2021 (RYW2021)
  !        *** Yu et al. CRST 2022
  !        *** Yu JMSE 2022
  !        *** Meylan et al. Ocean Modeling 2021
  !
  !  6. Switches :
  !
  !     See subroutine documentation.
  !
  !  7. Source code :
  !/
  !/ ------------------------------------------------------------------- /
  !/
  ! Data structures shared with IC4_ww3.h (layout must match)
  !
  TYPE, BIND(C) :: IC4_SETTINGS
    INTEGER(C_INT) :: NK, NTH, METHOD, NIC4
    REAL(C_FLOAT)  :: FMIN, KIBK, TPI
  END TYPE IC4_SETTINGS
  !
  TYPE, BIND(C) :: IC4_COEFS
    INTEGER(C_INT) :: GIVEN1, GIVEN2, GIVEN3, GIVEN4, GIVEN5
    REAL(C_FLOAT)  :: COEF1, COEF2, COEF3, COEF4, COEF5, COEF6, COEF7, &
         COEF8
  END TYPE IC4_COEFS
  !
  PRIVATE :: IC4_SETTINGS, IC4_COEFS
  PUBLIC :: W3SIC4
  !/
CONTAINS
  !/ ------------------------------------------------------------------- /
  !>
  !> @brief S_{ice} source term using 5 parameters read from input files.
  !>
  !> @param[in]  A      Action density spectrum (1-D).
  !> @param[in]  DEPTH  Local water depth.
  !> @param[in]  CG     Group velocities.
  !> @param[in]  IX     Grid index.
  !> @param[in]  IY     Grid index.
  !> @param[out] S      Source term (1-D version).
  !> @param[out] D      Diagonal term of derivative (1-D version).
  !>
  !> @author C. Collins
  !> @author E. Rogers
  !> @date   24-Feb-2017
  !>
  SUBROUTINE W3SIC4 (A, DEPTH, CG, IX, IY, S, D)
    !/
    !/                  +-----------------------------------+
    !/                  | WAVEWATCH III           NOAA/NCEP |
    !/                  |           C. Collins              |
    !/                  |           E. Rogers               |
    !/                  |                        FORTRAN 90 |
    !/                  | Last update :         15-Dec-2026 |
    !/                  +-----------------------------------+
    !/
    !/    03-Dec-2015 : Origination                         ( version 5.09 )
    !/                     (starting from IC1)                (C. Collins)
    !/    03-Dec-2015 : W3SIC4 created, Methods 1,2,3,4       (C. Collins)
    !/    21-Jan-2016 : IC4 added to NCEP repository          (E. Rogers)
    !/    27-Jan-2016 : Method 5 added (step function)        (E. Rogers)
    !/    08-Apr-2016 : Method 6 added (namelist step funct.) (E. Rogers)
    !/    24-Feb-2017 : Corrections to Methods 1,2,3,4        (E. Rogers)
    !/    13-Apr-2017 : Method 7 added (Doble et al. 2015)    (E. Rogers)
    !/    11-Jan-2024 : Method 8 added (Meylan et al. 2018)   (E. Rogers)
    !/    11-Jan-2024 : Method 9 added (Rogers et al., 2021)
    !/                                      denoted "RYW2021" (E. Rogers)
    !/    14-Aug-2024 : Method 10 added (Meylan et al. 2021)  (E. Thomas)
    !/    15-Aug-2025 : Safety fix for negative hice          (E. Rogers)
    !/    15-Dec-2026 : Calculation in C++                  ( version 4.xx )
    !/
    !/        FIXME   : Move field input to W3SRCE and provide
    !/     (S.Zieger)   input parameter to W3SIC1 to make the subroutine
    !/                : versatile for point output processors ww3_outp
    !/                  and ww3_ounp.
    !/
    !/    Copyright 2009 National Weather Service (NWS),
    !/       National Oceanic and Atmospheric Administration.  All rights
    !/       reserved.  WAVEWATCH III is a trademark of the NWS.
    !/       No unauthorized use without permission.
    !/
    !  1. Purpose :
    !
    !     S_{ice} source term using 5 parameters read from input files.
    !     These parameters are allowed to vary in space and time.
    !     The parameters control the exponential decay rate k_i
    !     Since there are 5 parameters, this permits description of
    !     dependence of k_i on frequency or wavenumber.
    !
    !/ ------------------------------------------------------------------- /
    !
    !  2. Method :
    !
    !     Apply parametric/empirical functions, e.g. from the literature.
    !     1) Exponential fit to Wadhams et al. 1988, Table 2
    !     2) Polynomial fit, Eq. 3 from Meylan et al. 2014
    !     3) Quadratic fit to Kohout & Meylan'08 in Horvat & Tziperman'15
    !        Here, note that their eqn is given as ln(alpha)=blah, so we
    !        have alpha=exp(blah).
    !        Note from ER:
    !        This implementation has two things to keep in mind:
    !          1) This is a scattering model, applied as dissipation,
    !             which is not correct.
    !          2) This is not actually HT15! The alpha of HT15 has
    !             different meaning from alpha of CR17, as follows:
    !             HT15: decay is exp(-alpha*Lambda) where Lambda
    !                   is the number of floes encountered.
    !             CR17: decay is exp(-alpha*x)
    !             Thus, CR17's implementation of HT15 is equivalent to
    !             the actual HT15 only if one assumes one floe encountered
    !             per meter. This is very strong attenuation, as shown in
    !             Figure 3 of CR17! This problem might be fixed by computing
    !             an encounter interval length scale from an a_ice and d_ice
    !             provided by the user...or a length scale provided by the 
    !             user.
    !             See also: page 3 of Rogers et al. (RYW2021).
    !     4) Eq. 1 from Kohout et al. 2014
    !
    !     5) Simple step function for ki as a function of frequency
    !          with up to 4 "steps". Controlling parameters KIx and FCx are
    !          read in as input fields, so they may be nonstationary and
    !          non-uniform in the same manner that ice concentration and
    !          water levels may be nonstationary and non-uniform.
    !                                          444444444444
    !                               33333333333
    !                   222222222222
    !      1111111111111
    !                  ^            ^          ^
    !                  |            |          |
    !                  5            6          7
    !      Here, 1 indicates ki=KI1=ICECOEF1 (ICEP1)
    !            2 indicates ki=KI2=ICECOEF2 (ICEP2)
    !            3 indicates ki=KI3=ICECOEF3 (ICEP3)
    !            4 indicates ki=KI4=ICECOEF4 (ICEP4)
    !            5 indicates freq cutoff #1 =FC5=ICECOEF5 (ICEP5)
    !            6 indicates freq cutoff #2 =FC6=ICECOEF6 (MUDD)
    !            7 indicates freq cutoff #3 =FC7=ICECOEF7 (MUDT)
    !     freq cutoff is given in Hz, freq=1/T (not sigma)
    !     Examples using hindcast, inversion with uniform ki:
    !        5.1) Beaufort Sea, AWAC mooring, 2012, Aug 17 to 20
    !             0.0418 Hz to 0.15 Hz : ki=10e-6
    !             0.15 Hz to 0.175 Hz : ki=11e-6
    !             0.175 Hz to 0.25 Hz : ki=15e-6
    !             0.25 Hz to 0.5 Hz : ki=25e-6
    !        5.2) Beaufort Sea, AWAC mooring, 2012, Oct 27 to 30
    !             0.0418 Hz to 0.1 Hz : ki=5e-6
    !             0.1 Hz to 0.12 Hz : ki=7e-6
    !             0.12 Hz to 0.16 Hz : ki=15e-6
    !             0.16 Hz to 0.5 Hz : ki=100e-6
    !             ICEP1=KI1=5.0e-6
    !             ICEP2=KI2=7.0e-6
    !             ICEP3=KI3=15.0e-6
    !             ICEP4=KI4=100.0e-6
    !             ICEP5=FC5=0.10
    !             MUDD=FC6=0.12
    !             MUDT=FC7=0.16
    !             In terms of the 3-character IDs for "Homogeneous field
    !             data" in ww3_shel.inp, these are, respectively, IC1, IC2,
    !             IC3, IC4, IC5, MDN, MTH, and so this might look like:
    !                'IC1' 19680606 000000   5.0e-6
    !                'IC2' 19680606 000000   7.0e-6
    !                'IC3' 19680606 000000   15.0e-6
    !                'IC4' 19680606 000000   100.0e-6
    !                'IC5' 19680606 000000   0.10
    !                'MDN' 19680606 000000   0.12
    !                'MTH' 19680606 000000   0.16
    !
    !     6) Simple step function for ki as a function of frequency
    !          with up to 16 "steps". Controlling parameters KIx and FCx are
    !          read in as namelist parameters, so they are stationary and
    !          uniform. (If 16 steps is not enough, the number of steps can be
    !          increased at compile time by changing NIC4 in w3gdatmd.ftn.)
    !          The last non-zero FCx value should be a large number, e.g. 99 Hz
    !
    !                                          4444444444  <--- ki=ic4_ki(4)
    !                               3333333333             <--- ki=ic4_ki(3)
    !                   2222222222                         <--- ki=ic4_ki(2)
    !      11111111111                                     <--- ki=ic4_ki(1)
    !                 ^           ^           ^         ^
    !                 |           |           |         |
    !          ic4_fc(1)   ic4_fc(2)   ic4_fc(3) ic4_fc(4)=large number
    !       Example: Beaufort Sea, AWAC mooring, 2012, Oct 27 to 30
    !           &SIC4  IC4METHOD = 6,
    !                  IC4KI =    0.50E-05,   0.70E-05,   0.15E-04,
    !                             0.10E+00,   0.00E+00,   0.00E+00,
    !                             0.00E+00,   0.00E+00,   0.00E+00,
    !                             0.00E+00,
    !                  IC4FC =    0.100,      0.120,      0.160,
    !                             99.00,      0.000,      0.000,
    !                             0.000,      0.000,      0.000,
    !                             0.000
    !                             /
    !
    !     7) Doble et al. (GRL 2015), eq. 3. This is a function of ice
    !        thickness and wave period.
    !        ALPHA  = 0.2*(T^(-2.13)*HICE or
    !        ALPHA  = 0.2*(FREQ^2.13)*HICE
    !
    !     8) Meylan et al. (JGR 2018), eq. 48. "Model with Order 3 Power
    !        Law". The is denoted as the "M2" model by Liu et al. (JPO 2020)
    !        It is a function of ice thickness and wave period.
    !        ki  = ChfM2*h_ice*freq^3
    !        where ChfM2 is a coefficient of proportionality which formally
    !        includes viscosity, density, and gravity parameters, see
    !        Meylan et al. (JGR 2018) for details.
    !        ChfM2 has units of s3/m2
    !        It is equation 53 in Meylan et al. (2018) and equation 16 in
    !        Liu et al. (2020).
    !        This method is functionally the same as the "M2" model in IC5
    !        in WW3 (IC5 w/IC5VEMOD=3) and is redundantly included here as
    !        IC4M8 because it is in the same "family" as IC4M7 and IC4M9,
    !        being in the form of:
    !        ki=Chf * h_ice^m * freq^n .
    !        Calibrations:
    !        * Liu et al. has ChfM2=eta*(2*pi)^3/(1025*9.81^2)
    !        ** eta=14.0 for "Sikuliaq" case of Liu et al., so ChfM2=0.035
    !        ** eta=3.0 for "SIPEX" case of Liu et al., so ChfM2=0.0075
    !        * Rogers et al. (tech rep. 2021, "RYW2021") :
    !        ** Fit to Rogers et al. (CRST 2021 "RMK2021") ChfM2=0.059 (*SD*)
    !        suggested default is marked with "(*SD*)", for consistency
    !          with SWAN (v41.31AB or later)
    !
    !     9) Rogers et al. (tech. rep. 2021, "RYW2021"): the "monomial power
    !        fit" described in section 2.2.3. It is the general form above,
    !        ki=Chf * h_ice^m * freq^n but is constrained such that m=n/2-1.
    !        This constraint is derived by RYW2021 by invoking the scaling from
    !        Yu et al. (2019), which is based on Reynolds number with ice
    !        thickness as the relevant length scale.
    !        This is also given as equation 2 in Yu et al. (CRST 2022).
    !        Some calibrations are as follows:
    !        * RYW2021, calibration to RMK2021: Chf=2.9 and n=4.5  (*SD*)
    !        * Yu et al. (2022) calibration to RMK2021 : Chf=2.4 and n=4.46
    !          (noting that c_n=0.108 and Chf=c_n*(2*pi/sqrt(g))^n)
    !        * Yu (2022) adjusted the prior calibration to get better fit
    !          to higher frequency lab measurements and got:
    !          Chf=7.89 and n=4.8
    !        suggested default is marked with "(*SD*)", for consistency
    !          with SWAN (v41.31AB or later)
    !
    !     10) Meylan et al. 2021 (Ocean Modeling): ocean-wave attenuation 
    !         due to scattering by sea ice floes. 
    !     ------------------------------------------------------------------
    !
    !     For all methods, the user can specify namelist
    !     variables IC4FMIN and IC4KIBK such as:
    !     &SIC4 IC4METHOD = [...], IC4FMIN=0.08, IC4KIBK=1.0e-7, [...]
    !     This accomodates the situation where the empirically-derived
    !     dissipation is uncertain for the lowest frequencies, which can be
    !     the case if estimated dissipation rate is so small that it falls
    !     in the noise level for the estimation method. (This is common,
    !     since some ice types cause only very weak dissipation
    !     to low frequencies.) In the example above, the amplitude
    !     dissipation rate ki is set to some low background level
    !     dissipation IC4KIBK=1.0e-7 1/m when model frequency is less than
    !     0.08 Hz.
    !
    !     More verbose description of implementation of Sice in WW3:
    !      See documentation for IC1
    !
    !     Notes regarding numerics:
    !      See documentation for IC1
    !
    !  3. Parameters :
    !
    !     Parameter list
    !     ----------------------------------------------------------------
    !       A       R.A.  I   Action density spectrum (1-D)
    !       DEPTH   Real  I   Local water depth
    !       CG      R.A.  I   Group velocities.
    !       IX,IY   I.S.  I   Grid indices.
    !       S       R.A.  O   Source term (1-D version).
    !       D       R.A.  O   Diagonal term of derivative (1-D version).
    !     ----------------------------------------------------------------
    !
    !  4. Subroutines used :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      STRACE    Subr. W3SERVMD Subroutine tracing (!/S switch).
    !      PRT2DS    Subr. W3ARRYMD Print plot output (!/T1 switch).
    !      OUTMAT    Subr. W3ARRYMD Matrix output (!/T2 switch).
    !     ----------------------------------------------------------------
    !
    !  5. Called by :
    !
    !      Name      Type  Module   Description
    !     ----------------------------------------------------------------
    !      W3SRCE    Subr. W3SRCEMD Source term integration.
    !      W3EXPO    Subr.   N/A    ASCII Point output post-processor.
    !      W3EXNC    Subr.   N/A    NetCDF Point output post-processor.
    !      GXEXPO    Subr.   N/A    GrADS point output post-processor.
    !     ----------------------------------------------------------------
    !
    !  6. Error messages :
    !
    !     201  Ice parameters of method 5 or 6 missing (zero).
    !     202  Duplicate use of the mud parameters (BT8, BT9).
    !       1  Memory allocation failed in C++.
    !
    !  7. Remarks :
    !
    !     If ice parameter 1 is zero, no calculations are made.
    !     For questions, comments and/or corrections, please contact the
    !     authors in the updates list, above.
    !
    !     ALPHA = 2 * WN_I
    !     Though it may seem redundant/unnecessary to have *both* in the
    !       code, we do it this way to make the code easier to read and
    !       relate to other codes and source material, and hopefully avoid
    !       mistakes.
    !
    !     The source term is computed by the C++ routine W3SIC4_CPP
    !     (IC4_ww3.cpp, declared in IC4_ww3.h). The ice and mud
    !     parameters at the grid point and the error messages remain
    !     in this routine. DEPTH is no longer used (it was only used in
    !     test output), but is kept in the parameter list so that the
    !     calling routines are unchanged.
    !
    !     For sub-methods M3, M7, M8, and M9, ICECOEF1 (ICEP1) is used
    !     to represent ice thickness. When ice thickness is taken from an
    !     ice model such as CICE, we have encountered cases with spurious,
    !     small, negative values, which can result in NaNs in WW3. Thus,
    !     for these sub-methods, we set a lower limit of zero for ICECOEF1.
    !
    !/ ------------------------------------------------------------------- /
    !
    !  8. Structure :
    !
    !     See source code.
    !
    !  9. Switches :
    !
    !     !/S  Enable subroutine tracing.
    !
    ! 10. Source code :
    !
    !/ ------------------------------------------------------------------- /
    USE CONSTANTS, ONLY: TPI
    USE W3ODATMD, ONLY: NDSE
    USE W3SERVMD, ONLY: EXTCDE
    USE W3GDATMD, ONLY: NK, NTH, NSPEC, SIG, IC4PARS, DDEN, &
                        IC4_KI, IC4_FC, IC4_CN, NIC4, IC4_FMIN,    &
                        IC4_KIBK
    USE W3IDATMD, ONLY: ICEP1, ICEP2, ICEP3, ICEP4, ICEP5, &
                        MUDT, MUDV, MUDD, INFLAGS2
#ifdef W3_S
    USE W3SERVMD, ONLY: STRACE
#endif
    !
    IMPLICIT NONE
    !/
    INTERFACE
      FUNCTION W3SIC4_CPP ( A, CG, SIG, DDEN, KI, FC, CN, SETTINGS,    &
           COEFS, S, D ) BIND(C, NAME='w3sic4_cpp')
        IMPORT :: C_INT, C_FLOAT, IC4_SETTINGS, IC4_COEFS
        REAL(C_FLOAT), INTENT(IN)      :: A(*), CG(*), SIG(*), DDEN(*), &
             KI(*), FC(*), CN(*)
        TYPE(IC4_SETTINGS), INTENT(IN) :: SETTINGS
        TYPE(IC4_COEFS), INTENT(IN)    :: COEFS
        REAL(C_FLOAT), INTENT(OUT)     :: S(*), D(*)
        INTEGER(C_INT)                 :: W3SIC4_CPP
      END FUNCTION W3SIC4_CPP
    END INTERFACE
    !/
    !/ ------------------------------------------------------------------- /
    !/ Parameter list
    REAL, INTENT(IN)        :: CG(NK),   A(NSPEC), DEPTH
    REAL, INTENT(OUT)       :: S(NSPEC), D(NSPEC)
    INTEGER, INTENT(IN)     :: IX, IY
    !/
    !/ ------------------------------------------------------------------- /
    !/ Local parameters
    !/
#ifdef W3_S
    INTEGER, SAVE           :: IENT = 0
#endif
    INTEGER                 :: IERR
    TYPE(IC4_SETTINGS)      :: SETTINGS
    TYPE(IC4_COEFS)         :: COEFS
    !/
    !/ ------------------------------------------------------------------- /
    !/
#ifdef W3_S
    CALL STRACE (IENT, 'W3SIC4')
#endif
    !
    ! 0.  Ice and mud parameters at the grid point ----------------------- *
    !
    !   The INFLAGS2 tests are needed, because the fields that are not
    !   used are not allocated.
    !
    COEFS = IC4_COEFS(0, 0, 0, 0, 0, 0., 0., 0., 0., 0., 0., 0., 0.)
    IF (INFLAGS2(-7)) THEN
      COEFS%GIVEN1 = 1
      COEFS%COEF1  = ICEP1(IX,IY) ! a.k.a. IC1
    END IF
    IF (INFLAGS2(-6)) THEN
      COEFS%GIVEN2 = 1
      COEFS%COEF2  = ICEP2(IX,IY) ! etc.
    END IF
    IF (INFLAGS2(-5)) THEN
      COEFS%GIVEN3 = 1
      COEFS%COEF3  = ICEP3(IX,IY)
    END IF
    IF (INFLAGS2(-4)) THEN
      COEFS%GIVEN4 = 1
      COEFS%COEF4  = ICEP4(IX,IY)
    END IF
    IF (INFLAGS2(-3)) THEN
      COEFS%GIVEN5 = 1
      COEFS%COEF5  = ICEP5(IX,IY)
    END IF
    !
    ! Borrow from Smud (error if BT8 or BT9)
#ifdef W3_BT8
    WRITE (NDSE,*) 'DUPLICATE USE OF MUD PARAMETERS'
    CALL EXTCDE(202)
#endif
#ifdef W3_BT9
    WRITE (NDSE,*) 'DUPLICATE USE OF MUD PARAMETERS'
    CALL EXTCDE(202)
#endif
    IF (INFLAGS2(-2)) COEFS%COEF6 = MUDD(IX,IY) ! a.k.a. MDN
    IF (INFLAGS2(-1)) COEFS%COEF7 = MUDT(IX,IY) ! a.k.a. MTH
    IF (INFLAGS2(0 )) COEFS%COEF8 = MUDV(IX,IY) ! a.k.a. MVS
    !
    ! 1.  Settings ------------------------------------------------------- *
    !
    SETTINGS%NK     = NK
    SETTINGS%NTH    = NTH
    SETTINGS%METHOD = IC4PARS(1)
    SETTINGS%NIC4   = NIC4
    SETTINGS%FMIN   = IC4_FMIN
    SETTINGS%KIBK   = IC4_KIBK
    SETTINGS%TPI    = TPI
    !
    ! 2.  Computation in C++ --------------------------------------------- *
    !
    ! SIG(1:NK) is passed as SIG is dimensioned 0:NK+1.
    !
    IERR = W3SIC4_CPP ( A, CG, SIG(1:NK), DDEN(1:NK), IC4_KI, IC4_FC,       &
         IC4_CN, SETTINGS, COEFS, S, D )
    IF ( IERR .EQ. 201 ) THEN
      WRITE (NDSE,1001)'ICE PARAMETERS'
      CALL EXTCDE(201)
    ELSE IF ( IERR .NE. 0 ) THEN
      WRITE (NDSE,1000)
      CALL EXTCDE ( 1 )
    END IF
    !
    RETURN
    !
    ! Formats
    !
1000 FORMAT (/' *** WAVEWATCH III ERROR IN W3SIC4 : '/               &
        '     MEMORY ALLOCATION FAILED IN C++ (IC4_ww3.cpp)'/)
1001 FORMAT (/' *** WAVEWATCH III ERROR IN W3SIC4 : '/               &
        '     ',A,' REQUIRED BUT NOT SELECTED'/)
    !/
    !/ End of W3SIC4 --------------------------------------------------- /
    !/
  END SUBROUTINE W3SIC4
  !/
  !/ End of module W3SIC4MD ------------------------------------------ /
  !/
END MODULE W3SIC4MD
