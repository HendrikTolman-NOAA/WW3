!> @file
!> @brief Module for computing the quadruplet interaction.
!>
!> @author Gerbrant van Vledder  @date 9-Sep-2003
!>

!------------------------------------------------------------------------------
!>
!> @brief Module for computing the quadruplet interaction.
!>
!> @author Gerbrant van Vledder  @date 9-Sep-2003
!>

module m_xnldata
!------------------------------------------------------------------------------
!  module for computing the quadruplet interaction
!  Created by Gerbrant van Vledder
!
!  version 1.01   16/02/1999  Initial version
!          2.01   01/10/2001  various extensions added
!          3.1.01 01/10/2001  Array's for k4 -locus added
!          3.2    12/05/2002  Triplet data added
!          4.00   08/08/2002  Upgrade to version 4.0
!          4.01   19/08/2002  Various modifications for consistency reasons
!          5.01    9/09/2002  Length of strings aqname and bqname modified
!                             q_dstep added, step for BQF files
!                 11/09/2002  Filtering variables added
!          5.02   12/04/2003  Switch for triplet variables corrected
!          5.03   26/05/2003  Switch for lumping along locus added
!                 04/06/2003  Switch for Gauss-Legendre integration added
!                 06/06/2003  Switch iq_xdia added and NXDIA removed
!                 12/06/2003  Loop indices ik1,ia1,ik3,ia1 added
!                 16/06/2003  Switch IQ_SYM introduced
!                 04/09/2003  Version string set in subroutine q_version
!                 09/09/2003  Parameter id_facmax introduced
!                 01/12/2026  BIND(C) types and interface for the C++
!                             computation of the grid (xnl4v5_grid.cpp)
!                             work arrays of the loci removed
!------------------------------------------------------------------------------------
use, intrinsic :: iso_c_binding, only: c_int, c_float
implicit none
!
character(len=60) q_version    !< version string
!
character(len=20) sub_name     !< Name of active subroutine
character(len=20) qbase        !< base name for I/O files
character(len=20) qf_error     !< name of file with error messages
!
integer iufind  !< Specifies handling of unit numbers, see Z_FILEIO
integer iscreen !< identifier for screen, set in XNL_INIT
!
!  unit numbers for I/O
!
integer luq_bqf  !< binary file storing and retrieving precomputed loci
integer luq_cfg  !< user defined configuration
integer luq_err  !< file with error messages
integer luq_fil  !< test output for filtering
integer luq_grd  !< ASCII file storing and retrieving precomputed loci
integer luq_int  !< test file for test output of integration
integer luq_loc  !< statistics about computed loci
integer luq_log  !< logging
integer luq_prt  !< general print file for quadruplets
integer luq_trf  !< testing transformation of loci
integer luq_tst  !< test file for quadruplets
integer luq_txt  !< reading (error) text file
integer luq_t13  !< test of basis integration
!------------------------------------------------------------------------------
!  physical coefficients, to be obtained through interface XNL_INIT
!------------------------------------------------------------------------------
real q_grav     !< gravitational acceleration (Earth = 9.81 m/s^2)
real qf_tail    !< power of spectral tail of E(f), e.g. -4,, -4.5, -5
                !< these values must be set in the interface routine
!------------------------------------------------------------------------------
!  filtering coefficients
!------------------------------------------------------------------------------
real qf_krat     !< maximum ratio of the interacting wave numbers k1 and k3
real qf_dmax     !< maximum directional difference between k1 and k3
real qf_frac     !< fraction of maximum action density to filter
!
!  program switches, optionally to be reset in routine Q_SETCONFIG
!
integer iq_compact !< switch to compact data
!<                 == 0, do not compact
!<                 == 1, compact data by elimiting zero contribution along locus
!
integer iq_cple   !< type of coupling coefficient
!<                 == 1, deep water coefficient of Webb
!<                 == 2, deep water coefficient of Zakharov
!<                 == 3, finite depth coefficient of Hasselmann & Herterich
!<                 == 4, finite depth coefficient of Zakharov
!<                 == 5, finite depth coefficient of Lin & Perrie
!
integer iq_disp   !< type of dispersion relation, viz. depth dependency
!<                 == 1, deep water, possibly with geometric scaling
!<                 == 2, linear dispersion relation, w^2 = g.k.tanh(kd)
!<                 == 3, nonlinear dispersion relation
!
integer iq_dscale !<  switch to activate depth scaling according to
                  !<  Herterich and Hasselmann
                  !<  == 0, No depth scaling
                  !<  == 1, depth scaling activated
!
integer iq_filt   !<  switch to activate filtering in wave number space
                  !<  ==0, no filtering
                  !<  ==1, filtering activated
!
integer iq_gauleg !< switch for Gauss-Legendre interpolation
                  !<  == 0, No Gauss-Legendre, default
                  !<  > 0   Gauss-Legendre, iq_gauleg is number of points
!
integer iq_geom   !<  type of scaling
!<                 == 0, no geometric scaling, only directional scaling of loci
!<                 == 1, geometric scaling using Resio/Tracy method
!<                       only possible in the case IQ_DISP=1
!
integer iq_grid   !<  type of spectral grid
!<                 == 1, sector & symmetric around zero
!<                 == 2, sector & symmetric around zero & non-symmetric
!<                 == 3, full circle & non-symmetric
!
integer iq_integ  !< option to output integration results
                  !<  ==0 no output of integration
                  !<  ==1 only sum per locus
                  !<  ==2 also information per point on locus
                  !<  ==3 only basic line integrals
!
integer iq_interp !< type of interpolation to retrieve action density
                  !<  == 1, bi-linear interpolation in discrete spectrum (default)
                  !<  == 2, take nearest bins, on the basis of maximum weight
!
integer iq_locus  !<  Option for computation of locus
                  !<  ==1, explicit polar method with fixed k-step
                  !<  ==2, explicit polar method with adpative k-stepping
                  !<  ==3, explicit polar method with geometric k-spacing
!
integer iq_log    !<  switch to activate logging to file QBASE//.LOG
                  !<  == 0, No print output
                  !<  == 1, print output
!
integer iq_lump   !<  switch to activate lumping on locus
                  !<  == 0, No lumping
                  !<  == 1, Lumping along locus
!
integer iq_make   !<  option to make quadruplet grid
!<                    == 1, make when needed (default)
!<                    == 2, always make quadruplet grid
!<                    == 3, only make grid file
!
integer iq_mod    !<  option to redistribute points on locus
                  !<  == 0, Points will be used as computed by tracing algortihm
                  !<  == 1, Equi-distant spacing on points along locus (NLOC1)
!
integer iq_prt    !<  switch to activate print output, to file QBASE//.PRT
                  !<  == 0, No print output
                  !<  == 1, print output
!
integer iq_search !< switch to determine search for a proper grid
                  !< == 0, no search is carried out
                  !< == 1, search nearest (relative) interaction grid
!
integer iq_screen !< option to send output to the screen
                  !<  == 0, no output is send to screen
                  !<  == 1, output is send to screen
!
integer iq_sym    !< switch to activate use of symmetry reduction
                  !<  == 0, no symmetries are used
                  !<  == 1, symmetry activated (default)
!
integer iq_test   !<  test level, output is directed to unit luqtst
                  !<  == 0, no test output
                  !<  == 1, output of basic I/O
                  !<  == 2, extensive test output
!
integer iq_trace  !<  trace option
                  !<  == 0, no trace of subroutine calls
                  !<  > 0,  maximum number of traces per subroutine
                  !<  < 0,  as for >0 but now output is send to the screen
!
integer iq_trf    !<  option to print transformed loci to special output file
                  !<  == 0, no output to data file unit luqtrf
                  !<  == 1, test output from routine Q_GETLOCUS
!
integer iq_t13    !< option to output T13 integration
                  !<  ==0, no output
                  !<  ==1, test output of T13 per locus
!
integer iq_xdia   !< switch to activate output to extended DIA data file
                  !<   == 0, no output
                  !<   >  0, output to data file, but only when lumping is also
                  !<         activated
!---------------------------------------------------------------------------------------
!
!
! grid administration
!
character(len=13) aqname       !< name of ASCII grid file
character(len=13) bqname       !< name of binary quadruplet grid file
character(len=13) lastquadfile !< name of last retrieved BQF file
character(len=21) q_header     !< header of Binary Quadruplet File as intended in BQF-file
character(len=21) r_header     !< header of Binary Quadruplet File as exists in BQF-file
logical lq_grid                !< flag to make (new) interaction grid
!
integer nkq     !< number of wave numbers of quad-grid
integer naq     !< number of angles of quad-grad
integer ncirc   !< number of angles on a full circle
!
integer ia_k1,ik_k1 !< indices of main loop variables
integer ia_k3,ik_k3 !< indices of main loop variables
!
real fqmin      !< lowest frequency in Hz
real fqmax      !< highest frequency in Hz
real q_sector   !< half plane width in degrees (for iq_grid=1,2)
real q_dstep    !< step size for generating BQF files
!
integer, parameter :: mq_stack=10 !< maximum number of elements in stack
!
integer mlocus   !< maximum number of points on locus for defining arrays
integer nlocus0  !< preferred number of points on locus
integer nlocus1  !< number of points on locus as computed in Q_CMPLOCUS
integer klocus   !< number of points on locus as stored in quadruplet database
                 !< based on nlocus0, iq_gauleg and iq_lump (without compacting)
                 !< used in Q_ALLOCATE to define size of data arrays
integer nlocus   !< number of points on locus, equal to klocus
!
real kqmin       !< lowest wave number
real kqmax       !< highest wave number
real wk_max      !< maximum weight for wave number interpolation, set in Q_INIT
!
real k0x,k0y,dk0 !< components of initial wave number of locus,
real krefx,krefy !< components of reference wave number for quad-grid
real k1x,k1y     !< components of k1 wave number
real k2x,k2y     !< components of k2 wave number
real k3x,k3y     !< components of k3 wave number
real k4x,k4y     !< components of k4 wave number
real px,py       !< components of difference k1-k3 wave number
real pmag        !< magnitude of P-vector
real pang        !< angle related of P-vector, Pang = atan2(py,px), (radians)
real sang        !< angle of symmytry axis of locus, SANG = PANG +/ pi° (radians)
real xang        !< angle of locus for the case that w1=w3, Xang=atan2(-px,py), (radians)
real q           !< difference of radian frequencies, used in Resio-Tracy method
real kmin_loc    !< minimum wave number of locus along symmetry axis
real kmax_loc    !< maximum wave number of locus along symmetry axis
real kmid        !< wave number at midpoint of locus along symmetry axis
real kmidx       !< x-component of wave number at midpoint of locus along symmetry axis
real kmidy       !< y-component of wave number at midpoint of locus along symmetry axis
real loc_crf     !< circumference of locus in (kx,ky)-space
real loc_area    !< area of locus, measured in (kx-ky)- space
real loc_xz      !< x-coordinate of center of gravity of locus in (kx,ky)-space
real loc_yz      !< y-coordinate of center of gravity of locus in (kx,ky)-space
!
!  data for extended input k-grid, necessary when input grid is smaller than
!  internal k-grid.
!
! real fackx                            ! geometric spacing factor of input grid
! integer nkx                           ! new number of k-rings of extended input grid
! real, allocatable :: kx(:)            ! extended k-grid
! real, allocatable :: nspecx(:,:)      ! extended action density spectrum
!
!  information about pre_computed locus, only half the angles need to be saved
!
!
integer, allocatable :: quad_nloc(:,:)   !< number of points on locus
integer, allocatable :: quad_ik2(:,:,:)  !< lower wave number index of k2
integer, allocatable :: quad_ia2(:,:,:)  !< lower direction index of k2
integer, allocatable :: quad_ik4(:,:,:)  !< lower wave number index of k4
integer, allocatable :: quad_ia4(:,:,:)  !< lower direction index of k4
real, allocatable :: quad_w1k2(:,:,:)    !< weight 1 of k2
real, allocatable :: quad_w2k2(:,:,:)    !< weight 2 of k2
real, allocatable :: quad_w3k2(:,:,:)    !< weight 3 of k2
real, allocatable :: quad_w4k2(:,:,:)    !< weight 4 of k2
real, allocatable :: quad_w1k4(:,:,:)    !< weight 1 of k4
real, allocatable :: quad_w2k4(:,:,:)    !< weight 2 of k4
real, allocatable :: quad_w3k4(:,:,:)    !< weight 3 of k4
real, allocatable :: quad_w4k4(:,:,:)    !< weight 4 of k4
real, allocatable :: quad_zz  (:,:,:)    !< compound product of cple*ds*sym/jac
!
!  The work arrays of the loci (X2_LOC ... WT_K4) are kept in C++
!  (xnl4v5_grid.cpp) since the computation of the grid was moved to C++
!
real, allocatable :: dt13(:)    !< increment along locus
!
real, allocatable :: q_xk(:)    !< extended wave number array starting at index 0
real, allocatable :: q_sk(:)    !< step size of extended wave number array
real sk_max                     !< maximum wave number in extended array
!
real, allocatable :: q_k(:)     !<  wave number grid [1/m]
real, allocatable :: q_dk(:)    !<  width of wave number bins [1/m]
real, allocatable :: q_kpow(:)  !<  wave number to a certain power, used in filtering
real, allocatable :: q_f(:)     !<  frequencies accociated to wave number/depth
real, allocatable :: q_df(:)    !<  step size of frequency grid
real, allocatable :: q_sig(:)   !<  radian frequencies associated to wave number/depth
real, allocatable :: q_dsig(:)  !<  step size of radian frequency grid
real, allocatable :: q_cg(:)    !<  group velocity (m/s)
real, allocatable :: q_a(:)     !<  directions of quadruplet grid in radians
real, allocatable :: q_ad(:)    !<  directions of quadruplet grid in degrees
real, allocatable :: a(:,:)     !<  Action density on wave number grid A(sigma,theta)
real, allocatable :: nspec(:,:) !<  Action density on wave number grid N(kx,ky)
real, allocatable :: nk1d(:)    !<  Internal 1d action density spectrum N(k)
real, allocatable :: qnl(:,:)   !<  Nonlinear energy transfer Snl(k,theta)
!
integer id_facmax                   !< Factor for determining range of depth search (Q_SEARCHGRID)
real q_dird1,q_dird2                !< first and last direction of host model (via XNL_INIT) degrees
real q_depth                        !< local water depth in m
real q_maxdepth                     !< maximum water depth, set in XNL_INIT, used in Q_CTRGRID
real q_mindepth                     !< minimum water depth, set in XNL_INIT, used in Q_CTRGRID
real q_lambda                       !< geometric scaling factor for 'deep' water loci
real q_scale                        !< additional scale factor resulting from SEARCH for neasrest grid
!
real eps_q                          !< absolute accuracy for check of Q
real eps_k                          !< absolute accuracy for equality check of k
real rel_k                          !< relative accuracy for equality check of k
!
integer iq_stack                    !< Sequence number of stack with subroutine calls
character(len=21) cstack(mq_stack)  !< Stack with module names
!
!  characteristics of locus
!
real crf1     !< estimated circumference of locus
!---------------------------------------------------------------------------------
!
!  information about type of grid
!
integer iaref       !<  index of first angle of reference wave numbers
integer iamax       !<  maximum difference in indices for sector grids
integer iaq1,iaq2   !<  indices of do-loop for directions
integer iag1,iag2   !<  range of directions for precomputed interaction grid
real q_ang1,q_ang2  !<  lower and upper angle of grid in degrees
real q_delta        !<  directional spacing of angular grid in radians
real q_deltad       !<  directional spacing of angular grid in degrees
!
real q_ffac         !<  geometric factor between subsequent frequencies
real q_kfac         !<  geometric factor between subsequent wave numbers
                    !<  (only valid for IQ_IDISP==1)
real qk_tail        !< power of spectral tail of N(k), computed from qf_tail
!
!-----------------------------------------------------------------------------
!
!!/R real wq2(4)          ! interpolation weights for k2
!!/R real wq4(4)          ! interpolation weights for k4
!!/R real wqw             ! overall weight of contribution
!!/R real wtriq(40)       ! triplet weights
!!/R integer ikq2(4)      ! wave number index for k2
!!/R integer idq2(4)      ! angle index for k2
!!/R integer ikq4(4)      ! wave number index for k4
!!/R integer idq4(4)      ! angle index for k4
!!/R integer iktriq(40,3) ! k-indices of triplets
!!/R integer idtriq(40,3) ! direction indices of triplets

!
!============== General settings =================
!
integer iq_type   !<  method for computing the nonlinear interactions
!<                    depending on the value of iq_type a number of settings
!<                    for other processes or schematizations are set in Q_COMPU
!<  iq_type==1: deep water, symmetric spectrum, Webb coupling coefficient
!<           2: deep water computation with WAM depth scaling based on Herterich
!<              and Hasselmann (1980)
!<           3: finite depth transfer
!
integer iq_err    !<  counts the number of errors
!<                    if no error occurred, IQ_ERR = 0
!<                    for each occuring error, iq_err is incremented
!<                    errors are always terminating
!<                    routine Q_ERROR handles the reporting on the error
!
integer iq_warn   !<  counts the number of warnings
!
!  C++ translations of the physics functions (xnl4v5_physics.cpp, declared in
!  xnl4v5_physics.h), called from the Fortran functions with the same names
!
interface
  real(c_float) function x_disper_cpp(k, d, iq_disp, q_grav)               &
&   bind(c, name="x_disper_cpp")
    use, intrinsic :: iso_c_binding
    real(c_float), value, intent(in) :: k, d, q_grav
    integer(c_int), value, intent(in) :: iq_disp
  end function x_disper_cpp
  real(c_float) function x_cosk_cpp(k, q, pmag, iq_disp, q_depth, q_grav)  &
&   bind(c, name="x_cosk_cpp")
    use, intrinsic :: iso_c_binding
    real(c_float), value, intent(in) :: k, q, pmag, q_depth, q_grav
    integer(c_int), value, intent(in) :: iq_disp
  end function x_cosk_cpp
  real(c_float) function x_flocus_cpp(kxx, kyy, q, px, py, sqrtg, iq_disp, &
&   q_depth, q_grav) bind(c, name="x_flocus_cpp")
    use, intrinsic :: iso_c_binding
    real(c_float), value, intent(in) :: kxx, kyy, q, px, py, sqrtg, q_depth, q_grav
    integer(c_int), value, intent(in) :: iq_disp
  end function x_flocus_cpp
  real(c_float) function x_locus1_cpp(k2, q, pmag, sqrtg, iq_disp, q_depth, &
&   q_grav) bind(c, name="x_locus1_cpp")
    use, intrinsic :: iso_c_binding
    real(c_float), value, intent(in) :: k2, q, pmag, sqrtg, q_depth, q_grav
    integer(c_int), value, intent(in) :: iq_disp
  end function x_locus1_cpp
  real(c_float) function x_locus2_cpp(lambda, q, px, py, kmidx, kmidy,     &
&   sqrtg, iq_disp, q_depth, q_grav) bind(c, name="x_locus2_cpp")
    use, intrinsic :: iso_c_binding
    real(c_float), value, intent(in) :: lambda, q, px, py, kmidx, kmidy,   &
&     sqrtg, q_depth, q_grav
    integer(c_int), value, intent(in) :: iq_disp
  end function x_locus2_cpp
  real(c_float) function x_jacobian_cpp(x2, y2, x4, y4, q_depth, q_grav)   &
&   bind(c, name="x_jacobian_cpp")
    use, intrinsic :: iso_c_binding
    real(c_float), value, intent(in) :: x2, y2, x4, y4, q_depth, q_grav
  end function x_jacobian_cpp
  real(c_float) function x_cple_cpp(k1x, k1y, k2x, k2y, k3x, k3y, k4x, k4y,&
&   iq_cple, depth, grav) bind(c, name="x_cple_cpp")
    use, intrinsic :: iso_c_binding
    real(c_float), value, intent(in) :: k1x, k1y, k2x, k2y, k3x, k3y, k4x, &
&     k4y, depth, grav
    integer(c_int), value, intent(in) :: iq_cple
  end function x_cple_cpp
end interface
!
!  Settings and result of the C++ computation of the interaction grid
!  (xnl4v5_grid.cpp, structures XnlGridSettings and XnlGridStatus in
!  xnl4v5_grid.h), used in Q_MAKEGRID
!
type, bind(c) :: xnl_grid_settings
  integer(c_int) :: nkq, naq, iaref, iag1, iag2, iq_geom, iq_disp, iq_cple, &
&   iq_locus, iq_mod, iq_lump, iq_gauleg, iq_compact, iq_sym, nlocus0,       &
&   mlocus, mkq, maq, klocus, iq_err
  real(c_float) :: q_depth, q_grav, sqrtg, pi, dera, rade, eps_q, wk_max,    &
&   qk_tail, q_ang1, q_deltad, q_kfac, kqmin, q_sk_max
end type xnl_grid_settings
!
type, bind(c) :: xnl_grid_status
  integer(c_int) :: error        ! 0 success, otherwise xnl4v5::GridError
  integer(c_int) :: intp(7)      ! errors of the calls of Z_INTP1 (Q_MODIFY)
  integer(c_int) :: nztot1       ! number of stored points on the loci
  integer(c_int) :: nztot2       ! total number of points on the loci
  integer(c_int) :: nlocus       ! number of points on the last locus
end type xnl_grid_status
!
interface
  subroutine q_makegrid_cpp(settings, q_k, q_ad, quad_nloc, quad_ik2,       &
&   quad_ia2, quad_ik4, quad_ia4, quad_w1k2, quad_w2k2, quad_w3k2,          &
&   quad_w4k2, quad_w1k4, quad_w2k4, quad_w3k4, quad_w4k4, quad_zz, status) &
&   bind(c, name="q_makegrid_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_grid_settings, xnl_grid_status
    type(xnl_grid_settings), intent(in) :: settings
    real(c_float), intent(in) :: q_k(*), q_ad(*)
    integer(c_int), intent(out) :: quad_nloc(*), quad_ik2(*), quad_ia2(*),  &
&     quad_ik4(*), quad_ia4(*)
    real(c_float), intent(out) :: quad_w1k2(*), quad_w2k2(*), quad_w3k2(*), &
&     quad_w4k2(*), quad_w1k4(*), quad_w2k4(*), quad_w3k4(*), quad_w4k4(*), &
&     quad_zz(*)
    type(xnl_grid_status), intent(out) :: status
  end subroutine q_makegrid_cpp
end interface
!
!
!  indices for test output of actual integration
!  these values are set and optionally modified in Q_SETCONFIG
!
contains
!----------------------------------------------------------------------------------

!>  
!> @brief Initialize coefficients, integration space, file i/o for computation
!>  nonlinear quadruplet wave-wave interaction.
!>  
!> @details Set version number.
!>   Set unit unit numbers.
!>   Open quad related files.
!>   Optionally reset configuration by a back door option.
!>   Compute integration spaces for given water depths.
!>
!> @param[in]  sigma   Radian frequencies
!> @param[in]  dird    Directions (degrees)
!> @param[in]  nsigma  Number of sigma values
!> @param[in]  ndir    Number of directions
!> @param[in]  pftail  power of spectral tail, e.g. -4 or -5
!> @param[in]  x_grav  gravitational acceleration
!> @param[in]  depth   depths for which integration space must be computed
!> @param[in]  ndepth  Number of water depths
!> @param[in]  iquad   Type of method for computing nonlinear interactions
!> @param[in]  iqgrid  Type of grid for computing nonlinear interactions
!> @param[in]  iproc   Processor number, controls output file for MPI
!> @param[out] ierr    Error indicator. If no errors are detected IERR=0
!>
!> @author Gerbrant van Vledder @date 4-Sep-2003
!>  
!------------------------------------------------------------------------------
  
subroutine xnl_init(sigma,dird,nsigma,ndir,pftail,x_grav,depth,ndepth, &
&   iquad,iqgrid,iproc,ierr)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 4 September 2003
!   +---+ |   |  Release: 5.03
!         +---+
!
use m_fileio
use m_constants
! do not use m_xnldata
!
implicit none
!
!  0. Update history
!
!     10/01/2001   Initial version
!     14/02/2001   Release 3
!     06/11/2001   Depth forced to 1000 when iquad ==1,2
!     08/08/2002   Upgrade to version 4
!     19/08/2002   Extra test output
!     22/08/2002   User defined directions stored in Quad-system
!     26/08/2002   Minimum water depth in variable q_mindepth
!     09/09/2002   Initialized LASTQUADFILE
!     10/09/2002   Initialisation of Q_DSTEP
!     11/09/2002   Called of Q_ALLOC moved to location after Q_SETCFG
!                  Output unit luq_fil added
!     16/09/2002   Parameter IPROC added to take are of MPI
!     25/09/2002   Check added for directions of sector grid
!     25/04/2003   name q_alloc changed to q_allocate
!     04/06/2003   variable IQ_INT renamed IQ_INTEG
!     11/06/2003   Call to Q_SETCFG changed into Q_SETCONFIG
!                  Call to Q_CHKCFG changed into Q_CHKCONFIG
!                  Call to subroutine Q_SUMMARY added
!                  Compute size of points on locus, stored in KLOCUS
!     13/06/2003   Test parameters moved to Q_SETCONFIG
!     04/09/2003   Routine Q_SETVERSION added
!     04/07/2025   Remove labelled statements
!
!  1. Purpose:
!
!     Initialize coefficients, integration space, file i/o for computation
!     nonlinear quadruplet wave-wave interaction
!
!  2. Method
!
!     Set version number
!     Set unit unit numbers
!     Open quad related files
!     Optionally reset configuration by a back door option
!     Compute integration spaces for given water depths
!
!  3. Parameter list:
!
!Type   I/O              Name          Description
!------------------------------------------------------------------------------
integer, intent(in)  ::  nsigma        ! Number of sigma values
integer, intent(in)  ::  ndir          ! Number of directions
integer, intent(in)  ::  ndepth        ! Number of water depths
real, intent(in)     ::  sigma(nsigma) ! Radian frequencies
real, intent(in)     ::  dird(ndir)    ! Directions (degrees)
real, intent(in)     ::  pftail        ! power of spectral tail, e.g. -4 or -5
real, intent(in)     ::  depth(ndepth) ! depths for which integration space must be computed
real, intent(in)     ::  x_grav        ! gravitational acceleration
integer, intent(in)  ::  iquad         ! Type of method for computing nonlinear interactions
integer, intent(in)  ::  iqgrid        ! Type of grid for computing nonlinear interactions
integer, intent(in)  ::  iproc         ! Processor number, controls output file for MPI
integer, intent(out) ::  ierr          ! Error indicator. If no errors are detected IERR=0
!
!  4. Error messages
!
!     An error message is produced within the QUAD system.
!     If no errors are detected IERROR=0
!     otherwise IERROR > 0
!
!     ierr    Description of error
!     -------------------------------
!     1       Invalid value of iquad
!     2       Invalid value of iq_grid
!     3       Incompatability between iq_grid and input directions
!     4       Error in deleting *.ERR file
!     5       Error generated by Q_SETCONFIG
!     6       Error generated by Q_CHKCFG
!     7       Error generated by Q_CTRGRID
!
!  5. Called by:
!
!     host program, e.g. SWANQUAD4
!
!  6. Subroutines used:
!
!     Q_SETVERSION
!     Q_SETCONFIG
!     Q_CHKCFG
!     Q_SUMMARY
!     Q_ALLOCATE
!     Q_CTRGRID
!     Q_INIT
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!---------------------------------------------------------------------------------------
!
! Local parameters
!
integer iuerr     !< error indicator
integer idepth    !< index over water depths
integer igrid     !< status of quadruplet grid file
integer ia,ik     !< counters
!
real depmin       !< minimum water depth
real dstep        !< directional step
real dgap         !< directional gap between first and last direction
!
call q_setversion ! set version number
!------------------------------------------------------------------------------
! user defined settings
!------------------------------------------------------------------------------
q_mindepth = 0.1               ! Set minimum water depth
q_maxdepth = 2000              ! Set maximum water depth
q_dstep    = 0.1               ! Set minimum step for coding depth files
iscreen    = 6                 ! Identifier for screen output (UNIX=0, WINDOWS=6)
iufind     = 1                 ! search for unit numbers automatically
!----------------------------------------------------------------------------
! Initialisations
!
ierr     = 0                 ! set error condition
iq_stack   = 0                 ! initialize stack for tracing subroutines
qbase      = 'xnl4v5'          ! Base name for quadruplet files
qf_error   = 'xnl5_errors.txt' ! Text file with error messages
lastquadfile = 'quad?????.bqf' ! Initialize name of last retrieved quad file
!
!  set values of physical quantities
!  and store them in quad data area
!
q_grav    = x_grav        ! gravitational acceleration
qf_tail   = pftail        ! Power of parametric spectral tail
iq_type   = iquad         ! Type of method to compute transfer
iq_interp = 1             ! apply bi-linear interpolation
iq_prt    = 0             ! Print output on, to file /qbase/.prt
iq_test   = 0             ! test level
iq_trace  = 0             ! level of subroutine trace
iq_log    = 0             ! Set logging of q_routines off
iq_grid   = iqgrid        ! Grid type for computation of nonlinear transfer
iq_screen = 0             ! enable output to screen
!
!------------------------------------------------------------------------------
! Check input
!------------------------------------------------------------------------------
if(iq_type<1 .or. iq_type>3) then
  ierr = 1
  return
end if
!
if(iq_grid<1 .or. iq_grid>3) then
  ierr = 2
  return
end if
!
!  Retrieve size of spectral grid from input
!
fqmin = sigma(1)/(2.*pi)       ! minimum frequency in Hz
fqmax = sigma(nsigma)/(2.*pi)  ! maximum frequency in Hz
nkq   = nsigma                 ! number of frequencies/wave numbers
naq   = ndir                   ! number of directions
!
!  check if directions are given on full circle or in a symmetric sector
!----------------------------------------------------------------------------
!  1: compute directional step
!  2: compute gap between first and last
!  3: compare gap with step
!
dstep = dird(2)-dird(1)                          ! directional step
dgap = 180.- abs(180.- abs(dird(1)-dird(ndir)))  ! directional gap
!
!----------------------------------------------------------------------
if(iq_grid==1 .or. iq_grid==2) then
!
!  check if gap equal to step in the case of full circle
!
  if(abs(dstep-dgap) < 0.001) then
    ierr = 31
    return
  end if
!
!  check if sector is symmetric around zero in the case of sector grid
!
  if(abs(dird(1)+dird(ndir)) > 0.01) then
    ierr = 32
    return
  end if
end if
!
q_dird1 = dird(1)
q_dird2 = dird(ndir)
!
! assign unit numbers for QUAD related files
!
! If IUFIND=0, fixed prespecified unit numbers must be given
!    IUFIND=1, the numbers are searched automatically
!
if(iufind==0) then
  luq_err = 103
  luq_tst = 104
  luq_int = 105
  luq_log = 106
  luq_prt = 107
  luq_cfg = 108
  luq_bqf = 109
  luq_grd = 110
  luq_txt = 111
  luq_loc = 112
  luq_trf = 113
  luq_t13 = 114
  luq_fil = 117
end if
!
! delete old Error file, if it exists
!
call z_fileio(trim(qbase)//'.err','DF',iufind,luq_err,iuerr)
if(iuerr/=0) then
  call q_error('e','FILEIO','Problem in deleting error file *.ERR')
  ierr = 4
  return
end if
!
! create new files, first create logging file
!
call z_fileio(trim(qbase)//'.log','UF',iufind,luq_log,iuerr) ! logging
call z_fileio(trim(qbase)//'.prt','UF',iufind,luq_prt,iuerr) ! general print file
call z_fileio(trim(qbase)//'.tst','UF',iufind,luq_tst,iuerr) ! test output
!
!
write(luq_log,'(2a,i4)') 'XNL_INIT: ',trim(qbase)//'.log connected to :',luq_log
write(luq_log,'(2a,i4)') 'XNL_INIT: ',trim(qbase)//'.prt connected to :',luq_prt
write(luq_log,'(2a,i4)') 'XNL_INIT: ',trim(qbase)//'.tst connected to :',luq_tst
!
!
write(luq_prt,'(a)') '---------------------------------------------------------------'
write(luq_prt,'(a)') trim(q_version)
write(luq_prt,'(a)') 'Solution of Boltzmann integral using Webb/Resio/Tracy method'
write(luq_prt,'(a)') '---------------------------------------------------------------'
write(luq_prt,*)
write(luq_prt,'(a)') 'Initialisation'
write(luq_prt,*)
!
if(iproc >=0) write(luq_prt,'(a,i5)') '(MPI) processor number:',iproc
!---------------------------------------------------------------------------------
!   Reset configuration from file, using a backdoor
!---------------------------------------------------------------------------------
call q_setconfig(iquad)
if (iq_err /=0) then
  ierr = 5
  return
end if
!---------------------------------------------------------------------------------
!  check settings for inconsistencies
!---------------------------------------------------------------------------------
call q_chkconfig
if (iq_err /=0) then
  ierr = 6
  return
end if
!---------------------------------------------------------------------------------
! determine minimum size of number of points on locus as stored in database
!---------------------------------------------------------------------------------
klocus = nlocus0
if(iq_gauleg > 0) klocus = min(iq_gauleg,klocus)
if(iq_lump   > 0) klocus = min(iq_lump,klocus)
!---------------------------------------------------------------------------------
!  write summary of program settings
!---------------------------------------------------------------------------------
call q_summary
!----------------------------------------------------------------------------------
!  allocate data arrays
!-----------------------------------------------------------------------------
call q_allocate
!------------------------------------------------------------------------------
!  Generate interaction grid and coefficients for each valid water depth
!  Q_CTRGRID  controls grid generation
!------------------------------------------------------------------------------
do idepth=1,ndepth
  q_depth = depth(idepth)
!
  if(iquad==1 .or. iquad==2) q_depth = q_maxdepth
!
  if(q_depth < q_mindepth) then
    call q_error('w','DEPTH','Invalid depth')
    write(luq_err,'(a,e12.5,f10.2)') 'Incorrect depth & minimum:',q_depth,q_mindepth
  else
    call q_init
    call q_ctrgrid(2,igrid)
    if(iq_err /= 0) then
      ierr = 7
      return
    end if
  end if
!
  if(iquad==1 .and. ndepth > 0) then
    write(luq_prt,'(a)') 'XNL_INIT: For deep water only one grid suffices'
    exit
  end if
end do
!
return
end subroutine xnl_init

!>
!> @brief Compute nonlinear transfer for a given action density spectrum
!>  on a given sigma and direction grid (Webb/Resio/Tracy/Van Vledder).
!>
!>
!> @param[in]   aspec    Action density spectrum as a function of (sigma,theta)
!> @param[in]   sigma    radian frequencies
!> @param[in]   angle    directions in radians (sector or full circle)
!> @param[in]   nsig     number of frequencies (sigma)
!> @param[in]   ndir     number of directions
!> @param[in]   depth    water depth
!> @param[in]   iquad    method of computing nonlinear quadruplet interactions
!> @param[out]  xnl      nonlinear quadruplet interaction computed with a certain exact method (k,theta)
!> @param[out]  diag     diagonal term for semi-implicit integration
!> @param[in]   iproc    MPI processor number
!> @param[out]  ierr     error indicator
!>
!> @author Gerbrant Ph. van Vledder @date 27-Sep-2002
!>
!-----------------------------------------------------------------------------!

subroutine xnl_main(aspec,sigma,angle,nsig,ndir,depth,iquad,xnl,diag, &
&   iproc, ierr)
!-----------------------------------------------------------------------------!
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant Ph. van Vledder
!   |   +---+
!   |   | +---+  Last update: 27 Sept. 2002
!   +---+ |   |  Release: 5.0
!         +---+
!
! do not use m_xnldata
use serv_xnl4v5
!
implicit none
!
!  0. Update history
!
!     25/02/1999 Initial version
!     25/07/1999 Various restructurations
!     12/10/1999 Error handling improved
!     15/10/1999 Existing test file deleted
!     25/10/1999 Parameter iq_filt added
!     29/10/1999 iq_call renamed to i_qmain and save statement added
!     08/12/1999 Call to CHKLAW included
!     16/12/1999 Extra output and check for wave number range
!     27/12/1999 Expansion of k-grid now in new subroutine Q_EXPAND
!     06/01/2000 Deallocate of KX and NSPECX removed
!     08/01/2000 Recontructed, subroutine Q_WRTVV splitted off
!     12/01/2000 Diagonal term added to interface
!     26/06/2000 Name changed to XNL_MAIN
!     01/02/2001 Interface change, spectrum must be given as Action density(sigma,theta)
!     06/11/2001 Water depth forced to 1000 when IQUAD==1,2
!     13/08/2002 Upgrade to release 4.0
!     20/08/2002 Action density array copied to internal A-array
!     09/09/2002 Upgrade to release 5
!     16/09/2002 Parameter IPROC included to take care of MPI processors
!     27/09/2002 Description of input argument SIGMA corrected
!     04/07/2025 Remove labelled statements
!
!  1. Purpose:
!
!     Compute nonlinear transfer for a given action density spectrum
!     on a given sigma and direction grid
!
!  2. Method
!
!     Webb/Resio/Tracy/Van Vledder
!
!  3. Parameter list:
!
! Type    I/O          Name               Description
!---------------------------------------------------------------------------------------------
integer,intent(in)  :: nsig             ! number of frequencies (sigma)
integer,intent(in)  :: ndir             ! number of directions
integer,intent(in)  :: iquad            ! method of computing nonlinear quadruplet interactions
integer, intent(in) :: iproc            ! MPI processor number
!
real,   intent(in)  :: aspec(nsig,ndir) ! Action density spectrum as a function of (sigma,theta)
real,   intent(in)  :: sigma(nsig)      ! radian frequencies
real,   intent(in)  :: angle(ndir)      ! directions in radians (sector or full circle)
real,   intent(in)  :: depth            ! water depth
real,   intent(out) :: xnl(nsig,ndir)   ! nonlinear quadruplet interaction computed with
!                                         a certain exact method (k,theta)
real,   intent(out) :: diag(nsig,ndir)  ! diagonal term for semi-implicit integration
integer, intent(out) :: ierr            ! error indicator
!
!--------------------------------------------------------------------------------
!
!  4. Error messages
!
!  5. Called by:
!
!     host program
!
!  6. Subroutines used
!
!     Q_DSCALE        WAM depth scaling
!     Q_XNL4V4        Xnl using Webb/Resio/Tracy/VanVledder
!     Q_STACK         Stack administration
!     Q_CHKCONS       Check conservation of energy, action and momentum
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code:
!--------------------------------------------------------------------------------
!     local variables
!
integer, save :: i_qmain    !< counter number of calls of XNL_MAIN
integer i_qlast             !< value of iquad in last call
!
integer isig         !< counter for sigma values
integer idir         !< counter of directions
real q_dfac          !< depth scale factor for nonlinear transfer
!
real sum_e           !< sum of energy
real sum_a           !< sum of action
real sum_mx          !< sum of momentum in x-direction
real sum_my          !< sum of momentum in y-direction
!
data i_qmain /0/     !< keep track of number of calls of XNL_MAIN
data i_qlast /0/     !< keep track of last call with IQUAD
!
!--------------------------------------------------------------------------------
!
iq_stack =0          ! initialize stack order every time qmain is called
!
call q_stack('+xnl_main')
!
i_qmain = i_qmain + 1
!
if(iq_prt>=1) then
  write(luq_prt,*)
  write(luq_prt,'(a,i4,f16.3,i4)') 'XNL_MAIN: Input arguments: iquad depth iproc:',&
&  iquad,depth,iproc
end if
!
! initialisations for error handling
!
iq_err  = 0             ! No errors detected at start
q_depth = depth         ! water depth to be used in computation
!
if(iquad==1 .or. iquad==2) q_depth=1000.
!     !
!  check water depth to be used in computation
!
if(q_depth < q_mindepth) then
  xnl = 0.
  call q_error('w','DEPTH','Zero transfer returned')
  ierr = 1
else
  !
  !  check if iquad has changed since last call, this is no more allowed
  !
  !!if (iquad /= i_qlast .and. i_qmain/=1) then
  !!  call q_error('e','IQUAD','Value of IQUAD differs from initial value')
  !!  ierr = 1
  !!end if
  !-----------------------------------------------------------------------------+
  !  main choice between various options                                        |
  !-----------------------------------------------------------------------------+
  !
  if(iquad>=1 .and. iquad <=3) then
  !
    a = aspec
    call q_xnl4v4(aspec,sigma,angle,nsig,ndir,depth,xnl,diag,ierr)
  !
    if(ierr/=0) then
      call q_error('e','wrtvv','Problem in Q_XNL4V4')
    else
    !------------------------------------------------------------------------------
    ! compute scale factor to include WAM depth scaling
    !------------------------------------------------------------------------------
    !
      if(iq_dscale ==1) then
        call q_dscale(aspec,sigma,angle,nsig,ndir,depth,q_grav,q_dfac)
    !
        xnl = xnl*q_dfac
    !
        if(iq_prt >=1) write(luq_prt,'(a,f7.4)') 'XNL_MAIN depth scale factor:',q_dfac
      end if
    end if
  end if
end if

if(ierr==0) then
!
!  check conservation laws
!
  call q_chkcons(xnl,nsig,ndir,sum_e,sum_a,sum_mx,sum_my)
!
  if(iq_prt >= 1) then
    write(luq_prt,'(a)')        'XNL_MAIN: Conservation checks'
    write(luq_prt,'(a,4e13.5)') 'XNL_MAIN: E/A/MOMX/MOMY:',sum_e,sum_a,sum_mx,sum_my
  end if
end if
!
ierr = iq_err
!
if(iq_log >= 1) then
  write(luq_log,*)
  write(luq_log,'(a,i4)') 'XNL_MAIN: Number of warnings:',iq_warn
  write(luq_log,'(a,i4)') 'XNL_MAIN: Number of errors  :',iq_err
end if
!
!!i_qlast = iquad
!
call q_stack('-xnl_main')
!
return
end subroutine
!------------------------------------------------------------------------------

!>
!> @brief Check configuration for non-linear transfer.
!>
!> @details Allocate data arrays.
!>
!> @author Gerbrant van Vledder @date 8-Aug-2003
!>

subroutine q_allocate
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 8 August 2003
!   +---+ |   |  Release: 5.0
!         +---+
!
! do not use m_xnldata
implicit none
!
!
!  0. Update history
!
!     05/10/1999  initial version
!     25/11/1999  logging output added
!     10/01/2001  Inconsistency fixed
!     01/10/2001  Array's for k4-locus added
!     08/08/2002  Upgrade to release 4.0
!     20/08/2002  Internal action density spectrum added A
!     11/09/2002  q_kpow added
!     25/04/2003  Name modified from q_alloc -> q_allocate
!                 Triplet array added
!     02/05/2003  Bug fixed in allocate of triplet arrays
!     11/06/2003  Array SYM_LOC added
!                 Parameter KLOCUS introduced for actual maximum size of locus
!     16/06/2003  Loci information included, moved from Q_XNL4V4
!     08/08/2003  Value of MLOCUS modified, now 1.3*NLOCUS0, was 1.2
!     01/12/2026  Work arrays of the loci removed, kept in C++ (xnl4v5_grid.cpp)
!
!  1. Purpose:
!
!     Check configuration for non-linear transfer
!
!  2. Method
!
!     Allocate data arrays
!
!  3. Parameters used
!
!  4. Error messaged
!
!  5. Called by:
!
!     XNL_INIT
!
!  6. Subroutines used
!
!     Q_STACK
!
!  7. Remarks
!
!  8. Stucture
!
!  9. Switches
!
!     /S  Subroutine tracing
!
! 10. Source code
!-------------------------------------------------------------------------------
!
!  Local variables
!-------------------------------------------------------------------------------
integer maq   !< number of theta elements in grid matrix
integer mkq   !< number of k-elements in grid matrix
!-------------------------------------------------------------------------------
call q_stack('+q_allocate')
!
if(iq_geom==0) then
  mkq = nkq*(nkq+1)/2
else
  mkq = nkq
end if
!
maq    = naq/2+1
mlocus = 1.3*nlocus0
!
if(iq_log >=1) write(luq_log,'(a,4i4)') &
&  'Q_ALLOCATE:  mkq maq mlocus klocus:',mkq,maq,mlocus,klocus
!
if (allocated (q_xk)) deallocate (q_xk)  ; allocate(q_xk(0:nkq))
if (allocated (q_sk)) deallocate (q_sk)  ; allocate(q_sk(0:nkq))
!
if (allocated (quad_nloc)) deallocate (quad_nloc) ;  allocate (quad_nloc(mkq,maq))
if (allocated (quad_ik2))  deallocate (quad_ik2)  ;  allocate (quad_ik2(mkq,maq,klocus))
if (allocated (quad_ia2))  deallocate (quad_ia2)  ;  allocate (quad_ia2(mkq,maq,klocus))
if (allocated (quad_ik4))  deallocate (quad_ik4)  ;  allocate (quad_ik4(mkq,maq,klocus))
if (allocated (quad_ia4))  deallocate (quad_ia4)  ;  allocate (quad_ia4(mkq,maq,klocus))
if (allocated (quad_w1k2)) deallocate (quad_w1k2) ;  allocate (quad_w1k2(mkq,maq,klocus))
if (allocated (quad_w2k2)) deallocate (quad_w2k2) ;  allocate (quad_w2k2(mkq,maq,klocus))
if (allocated (quad_w3k2)) deallocate (quad_w3k2) ;  allocate (quad_w3k2(mkq,maq,klocus))
if (allocated (quad_w4k2)) deallocate (quad_w4k2) ;  allocate (quad_w4k2(mkq,maq,klocus))
if (allocated (quad_w1k4)) deallocate (quad_w1k4) ;  allocate (quad_w1k4(mkq,maq,klocus))
if (allocated (quad_w2k4)) deallocate (quad_w2k4) ;  allocate (quad_w2k4(mkq,maq,klocus))
if (allocated (quad_w3k4)) deallocate (quad_w3k4) ;  allocate (quad_w3k4(mkq,maq,klocus))
if (allocated (quad_w4k4)) deallocate (quad_w4k4) ;  allocate (quad_w4k4(mkq,maq,klocus))
if (allocated (quad_zz))   deallocate (quad_zz)   ;  allocate (quad_zz(mkq,maq,klocus))
!
!  the work arrays of the loci are kept in C++ (xnl4v5_grid.cpp)
!
!if (allocated(t_wk2))  deallocate (t_wk2) ;     allocate (t_wk2(mlocus))
!if (allocated(t_wa2))  deallocate (t_wa2) ;     allocate (t_wa2(mlocus))
!if (allocated(t_wt2))  deallocate (t_wt2) ;     allocate (t_wt2(mlocus))
!if (allocated(t_wk4))  deallocate (t_wk4) ;     allocate (t_wk4(mlocus))
!if (allocated(t_wa4))  deallocate (t_wa4) ;     allocate (t_wa4(mlocus))
!if (allocated(t_wt4))  deallocate (t_wt4) ;     allocate (t_wt4(mlocus))
!if (allocated(t_sym))  deallocate (t_sym) ;     allocate (t_sym(mlocus))
!if (allocated(t_grad)) deallocate (t_grad);     allocate (t_grad(mlocus))
!if (allocated(t_cple)) deallocate (t_cple);     allocate (t_cple(mlocus))
!if (allocated(t_s))    deallocate (t_s)   ;     allocate (t_s(mlocus))
!if (allocated(t_ds))   deallocate (t_ds)  ;     allocate (t_ds(mlocus))
!
!------------------------------------------------------------------------------
!  allocate data arrays for transformation of locus information
!  and integration along locus
!-----------------------------------------------------------------------------
if (allocated(dt13)) deallocate (dt13) ; allocate(dt13(klocus))
!
!-------------------  spectral grid data ------------------------
!
if (allocated(q_k))    deallocate (q_k)   ;     allocate (q_k(nkq))
if (allocated(q_dk))   deallocate (q_dk)  ;     allocate (q_dk(nkq))
if (allocated(q_kpow)) deallocate (q_kpow);     allocate (q_kpow(nkq))
if (allocated(q_f))    deallocate (q_f)   ;     allocate (q_f(nkq))
if (allocated(q_df))   deallocate (q_df)  ;     allocate (q_df(nkq))
if (allocated(q_sig))  deallocate (q_sig) ;     allocate (q_sig(nkq))
if (allocated(q_dsig)) deallocate (q_dsig);     allocate (q_dsig(nkq))
if (allocated(q_cg))   deallocate (q_cg);       allocate (q_cg(nkq))
if (allocated(q_a))    deallocate (q_a)   ;     allocate (q_a(naq))
if (allocated(q_ad))   deallocate (q_ad)  ;     allocate (q_ad(naq))
!
!
if (allocated(nspec)) deallocate (nspec)  ;     allocate (nspec(nkq,naq))
if (allocated(a)) deallocate (a)          ;     allocate (a(nkq,naq))
if (allocated(nk1d))  deallocate (nk1d)   ;     allocate (nk1d(nkq))
!! if (allocated(qnl))   deallocate (qnl)    ;     allocate (qnl(nkq,naq))
!
if(iq_log >=1) then
  write(luq_log,'(a)')    'Q_ALLOCATE: size of arrays'
  write(luq_log,'(a,i4)') 'Q_ALLOCATE: mkq  :',mkq
  write(luq_log,'(a,i4)') 'Q_ALLOCATE: maq  :',maq
  write(luq_log,'(a,i4)') 'Q_ALLOCATE: nkq  :',nkq
  write(luq_log,'(a,i4)') 'Q_ALLOCATE: naq  :',naq
  write(luq_log,'(a,i4)') 'Q_ALLOCATE: mlocus:',mlocus
  write(luq_log,'(a,i4)') 'Q_ALLOCATE: klocus:',klocus
end if
!
call q_stack('-q_allocate')
!
return
end subroutine
!------------------------------------------------------------------------------

!>
!> @brief Check configuration for computation of non-linear transfer.
!>
!> @details Check each parameter setting.
!>
!> @author Gerbrant van Vledder @date 12-Jun-2003
!>

subroutine q_chkconfig
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 12 June 2003
!   +---+ |   |  Release: 5.0
!         +---+
!
!
!  0. Update history
!
!     28/12/1999  Initial version
!     05/10/1999  Test for iq_filt included
!     01/11/1999  Implicit none introduced
!     12/11/1999  Update of tests
!     22/11/1999  Update of tests
!     28/12/1999  Check of IQ_LOCUS added
!     02/01/2000  IQ_START removed
!     05/01/2000  IQ_INT added
!     08/08/2002  Upgrade to release 4
!     22/08/2002  Extra checks included
!     04/06/2003  parameter IQ_INT renamed IQ_INTEG
!                 Switches IQ_GAULEG, IQ_LUMP added
!     11/06/2003  Name changed from Q_CHKCFG to Q_CHKCONFIG
!                 Parameter iq_space removed
!     12/06/2003  Extra check on IMOD, KLOCUS and NLOCUS0
!     16/06/2003  Switch IQ_SYM added
!
!  1. Purpose:
!
!     Check configuration for computation of non-linear transfer
!
!  2. Method
!
!     Check of each parameter setting
!
!  3. Parameters used
!
!  4. Error messages
!
!  5. Called by:
!
!     XNL_INIT
!
!  6. Subroutines used:
!
!     Q_ERROR
!
!  7. Remarkds
!
!  8. Structure
!
!  9. Switches
!
!     /S  enable subroutine tracing
!
! 10. Source code
!-------------------------------------------------------------------------------------------
! do not use m_xnldata
implicit none
!
call q_stack('+Q_CHKCONFIG')
!
if(qf_tail > -1.) call q_error('e','CONFIG','Incorrect power of spectral: qf_tail')
!
if(iq_cple < 1 .or. iq_cple > 3) &
& call q_error('e','CONFIG','Invalid option for coupling coefficient iq_cple')
!
if(iq_compact < 0 .or. iq_compact > 1) &
& call q_error('e','CONFIG','iq_compact /= 0,1')
!
if(iq_filt < 0 .or. iq_filt > 1) &
& call q_error('e','CONFIG','iq_filt /= 0,1')
!
if(iq_gauleg < 0) &
&  call q_error('e','CONFIG','iq_gauleg <0')
!
if(iq_geom < 0 .or. iq_geom > 1) &
&  call q_error('e','CONFIG','iq_geom /= 0,1')
!
if(iq_interp < 1 .or. iq_interp > 2) &
&  call q_error('e','CONFIG','iq_interp /= 1,2')
!
if(iq_disp > 1 .and. iq_geom ==1) then
  call q_error('e','CONFIG','Invalid combination of iq_disp & iq_geom')
  write(luq_err,'(1x,a,2i4)') 'iq_disp iq_geom:',iq_disp,iq_geom
end if
!
if(iq_lump>0 .and. iq_gauleg>0) then
   call q_error('e','CONFIG','Lumping and Gauss-Legendre interpolation not together')
   write(luq_err,'(1x,a,2i4)') 'iq_lump iq_gauleg:',iq_lump,iq_gauleg
end if
!
if(iq_dscale < 0 .or. iq_dscale > 1) &
&  call q_error('e','CONFIG','Incorrect value for IQ_DSCALE, (0,1)')
!
if(iq_disp < 1 .or. iq_disp >2 ) &
&  call q_error('e','CONFIG','Incorrect value for IQ_DISP [DISP],(1,2) ')
!
if(iq_grid <1 .or. iq_grid > 3) &
&  call q_error('e','CONFIG','Incorrect value for IQ_GRID, (1,2,3)')
!
if(iq_integ < 0 .or. iq_make > 3) then
  call q_error('e','CONFIG','Invalid value for iq_integ')
  write(luq_err,'(1x,a,2i4)') 'iq_integ:',iq_integ
end if
!
if(iq_log < 0) &
&  call q_error('e','CONFIG','Incorrect value for IQ_LOG, (>=0) ')
!
if(iq_locus < 0 .or. iq_locus > 3) &
&  call q_error('e','CONFIG','Incorrect specifier for locus method')
!
if(iq_lump<0) then
  call q_error('e','CONFIG','Invalid value for iq_lump')
  write(luq_err,'(1x,a,2i4)') 'iq_lump:',iq_lump
end if
!
if(iq_make < 1 .or. iq_make > 3) then
  call q_error('e','CONFIG','Invalid value for iq_make')
  write(luq_err,'(1x,a,2i4)') 'iq_make:',iq_make
end if
!
if(iq_mod < 0 .or. iq_mod > 1) &
&  call q_error('e','CONFIG','Incorrect value for IQ_MOD [MOD] (0,1)')
!
if(iq_mod==0 .and. klocus<nlocus0) then
  call q_error('e','CONFIG','klocus < nlocus0')
  write(luq_err,'(a)') 'Lumping or Gauss-Integration enabled when IMOD=0'
end if
!
if(iq_prt < 0) &
&  call q_error('e','CONFIG','Incorrect value for IQ_PRT, (>=0) ')
!
!!if(iq_search==1 .and. iq_type/=3) &
!!&  call q_error('w','CONFIG','search option only active when IQUAD=3')
!
if(iq_sym <0 .or. iq_sym > 1) &
  call q_error('e','CONFIG','Incorrect value of IQ_SYM /=[0,1]')
!
if(iq_test < 0) &
&  call q_error('e','CONFIG','Incorrect value for IQ_TEST, (>=0) ')
!
if(iq_trf < 0 .or. iq_trf > 3) &
& call q_error('e','CONFIG','Incorrect value for IQ_TRF ')
!
!  parameter settings ------------------------------------------------
!
if(fqmin < 0) &
&  call q_error('e','CONFIG','Incorrect value for FQMIN')
!
if(fqmax < 0) &
&  call q_error('e','CONFIG','Incorrect value for FQMAX')
!
if(fqmax <= fqmin) &
&  call q_error('e','CONFIG','fmax <= fmin')
!
if(nkq < 1) &
& call q_error('e','CONFIG','Number of wave numbers NKQ < 0')
!
if(naq < 1) &
& call q_error('e','CONFIG','Number of directions NKQ < 0')
!
if(nlocus0 < 6) &
& call q_error('e','CONFIG','Preferred number of points on locus NLOCUS0 < 6')
!
if(q_sector < 40. .or. q_sector > 180.) &
&  call q_error('e','CONFIG','Sector too small (<40) or too large (>180)')
!
call q_stack('-Q_CHKCONFIG')
!
return
end subroutine
!------------------------------------------------------------------------------

!>
!> @brief Check conservation laws of non-linear transfer.
!>
!> @details The following conservation laws should be fulfilled:
!> @verbatim
!>     Wave Energy        SUME=0
!>     Wave Action        SUMA=0
!>     Momentum vector    SUMMX,SUMMY=0
!> @endverbatim
!> 
!> @param[in]   xnl           Transfer rate.
!> @param[in]   nk            Number of wave numbers.
!> @param[in]   ndir          Number of directions.
!> @param[out]  sum_e         Sum of wave energy.
!> @param[out]  sum_a         Sum of wave action.
!> @param[out]  sum_mx        Sum of momentum in x-direction.
!> @param[out]  sum_my        Sum of momentum in y-direction.
!>
!> @author Gerbrant van Vledder @date 13-Aug-2002 
!>

subroutine q_chkcons(xnl,nk,ndir,sum_e,sum_a,sum_mx,sum_my)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last Update:  13 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
implicit none
!
!  0. Update history
!
!     29/07/1999 Initial version
!     01/11/1999 Implicit none introduced
!     08/12/1999 Bug fixed in definition os momentum sum
!     13/08/2002 Upgrade to release 4.0
!
!  1. Purpose:
!
!     Check conservation laws of non-linear transfer
!
!  2. Method
!
!     The following conservation laws should be fulfilled:
!
!     Wave Energy        SUME=0
!     Wave Action        SUMA=0
!     Momentum vector    SUMMX,SUMMY=0
!
!
!  3. Parameter list:
!
!Type   I/O          Name     Description
!
integer, intent(in) :: nk         ! number of wave numbers
integer, intent(in) :: ndir       ! number of directions
real, intent(in)  :: xnl(nk,ndir) ! transfer rate
real, intent(out) :: sum_e        ! sum of wave energy
real, intent(out) :: sum_a        ! sum of wave action
real, intent(out) :: sum_mx       ! sum of momentum in x-direction
real, intent(out) :: sum_my       ! sum of momentum in y-direction
!
!  4. Error messages
!
!  5. Called by:
!
!     XNL_MAIN
!
!  6. Subroutines used
!
!     Q_STACK
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!     Local variables
!
real aa    ! action density
real ee    ! energy density
real kk    ! wave number
real momx  ! momentum in x-direction
real momy  ! momentum in y-direction
real qq    ! bin size
!
integer ia ! counter over directions
integer ik ! counter over wave numbers
!
!------------------------------------------------------------------------------
!
call q_stack('+q_chklaw')
!
!  initialize summations
!
sum_a  = 0.
sum_e  = 0.
sum_mx = 0.
sum_my = 0.
!
do ik=1,nkq
  qq = q_delta*q_dk(ik)
  kk = q_k(ik)
!
  do ia = 1,naq
    aa = xnl(ik,ia)
    ee = aa*q_sig(ik)
    momx = aa*kk*cos(q_a(ia))
    momy = aa*kk*sin(q_a(ia))
!
    sum_a  = sum_a  + aa*qq
    sum_e  = sum_e  + ee*qq
    sum_mx = sum_mx + momx*qq
    sum_my = sum_my + momy*qq
  end do
end do
!
call q_stack('-q_chklaw')
!
return
end subroutine
!------------------------------------------------------------------------------

!>
!> @brief Check resonance conditions of 4 interacting wave numbers
!>  for a given water depth and dispersion relation.
!>
!> @details The sum of wave number vectors and associated radian frequencies
!>  are computed:
!>
!> @verbatim
!>     k1 + k2 - (k3 + k4)
!>     w1 + w2 - (w3 + w4)
!>
!>     in which w_i = g k_i tanh(k_i d)
!> @endverbatim
!>
!> @param[inout] k1x     X-component of wave number vector k1
!> @param[inout] k1y     Y-component of wave number vector k1
!> @param[inout] k2x     X-component of wave number vector k2
!> @param[inout] k2y     Y-component of wave number vector k2
!> @param[inout] k3x     X-component of wave number vector k3
!> @param[inout] k3y     Y-component of wave number vector k3
!> @param[inout] k4x     X-component of wave number vector k4
!> @param[inout] k4y     Y-component of wave number vector k4
!> @param[inout] dep     Depth in m
!> @param[inout] sum_kx  Sum of x-components of quadruplet
!> @param[inout] sum_ky  Sum of y-components of quadruplet
!> @param[inout] sum_w   Sum of radian frequencies
!>
!> @author  Gerbrant Van Vledder  @date 9-Aug-2002
!>

subroutine q_chkres(k1x,k1y,k2x,k2y,k3x,k3y,k4x,k4y,dep,sum_kx,sum_ky,sum_w)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 9 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
implicit none
!
!  0. Update history
!
!     16/02/2001  Initial version
!     01/11/2001  Implicit none introduced
!     09/08/2002  Upgrade to release 4.0
!
!  1. Purpose:
!
!     Check resonance conditions of 4 interacting wave numbers
!     for a given water depth and dispersion relation
!
!  2. Method
!
!     The sum of wave number vectors and associated radian frequencies
!     are computed:
!
!     k1 + k2 - (k3 + k4)
!     w1 + w2 - (w3 + w4)
!
!     in which w_i = g k_i tanh(k_i d)
!
!  3. Parameter list:
!
! Type    I/O          Name       Description
!----------------------------------------------------------------------
real, intent(in)  ::   k1x     !  x-component of wave number vector k1
real, intent(in)  ::   k1y     !  y-component of wave number vector k1
real, intent(in)  ::   k2x     !  x-component of wave number vector k2
real, intent(in)  ::   k2y     !  y-component of wave number vector k2
real, intent(in)  ::   k3x     !  x-component of wave number vector k3
real, intent(in)  ::   k3y     !  y-component of wave number vector k3
real, intent(in)  ::   k4x     !  x-component of wave number vector k4
real, intent(in)  ::   k4y     !  y-component of wave number vector k4
real, intent(in)  ::   dep     !  depth in m
real, intent(out) ::   sum_kx  !  sum of x-components of quadruplet
real, intent(out) ::   sum_ky  !  sum of y-components of quadruplet
real, intent(out) ::   sum_w   !  sum of radian frequencies
!
!  4. Error messages
!
!  5. Subroutines used
!
!     X_DISPER
!
!  6. Called by:
!
!     Q_MAKEGRID
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!     Local variables
!
real w1,w2,w3,w4            ! radian frequecies of wave numbers
!!real x_disper               ! dispersion relation
sum_kx = (k1x + k2x) - (k3x + k4x)
sum_ky = (k1y + k2y) - (k3y + k4y)
!
!  compute radian frequency on the basis of current dispersion relation
!
w1 = x_disper(sqrt(k1x**2 + k1y**2),dep)
w2 = x_disper(sqrt(k2x**2 + k2y**2),dep)
w3 = x_disper(sqrt(k3x**2 + k3y**2),dep)
w4 = x_disper(sqrt(k4x**2 + k4y**2),dep)
!
sum_w = w1 + w2 - (w3 + w4)
!
return
end subroutine q_chkres

!------------------------------------------------------------------------------

!>
!> @brief Control of interaction grid administration.
!>
!> @details
!> @verbatim
!>  The generation of the database file depend on the control varaible of IQ_MAKE
!>    if IQ_MAKE==1, make a grid when needed
!>                2, always make grid
!>                3, make a grid and stop, useful for test purposes
!>
!>    The maximum number of points on the locus, as stored in the BQF file
!>    is read from the header and stored in the variable NLOCUS.
!>
!>  Input parameter values:
!>
!>    itask - task to perform by Q_CTRGRID
!>                ==1: read and check header block
!>                ==2: read and write grid file, according to setting of IQ_MAKE
!>
!>    igrid - status of grid checking 
!>                ==0: a proper grid exists
!>                ==1: grid file does not exist
!>                ==2: grid file exists, but it is incorrect
!>                ==3: read error in accessing grid information
!>
!> @endverbatim
!>
!> @param[in]  itask Task to perform by Q_CTRGRID.
!> @param[out] igrid Status of grid checking.
!>
!> @author Gerbrant van Vledder  @date  13-Sep-2003
!>

subroutine q_ctrgrid(itask,igrid)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 13 Sept. 2003
!   +---+ |   |  Release: 5.03
!         +---+
!
! do not use m_xnldata
use m_fileio
implicit none
!------------------------------------------------------------------------------
!  0. Update history
!
!     Version  Date    Modification
!
!     29/07/1999  Initial version
!     11/10/1999  Error messages via module
!     12/10/1999  File I/O of interaction grid files added, and consistency check
!     25/10/1999  Contents of q_header extended with iq_grid & iq_start & nlocus0
!     27/10/1999  Close statement after reading BQF file
!     01/11/1999  Close statments after call of Q_GRID
!     03/11/1999  Parameter IQ_MAKE included
!     22/11/1999  Use of z_fileio modified, use parameter IUERR if an attempt
!                 to open a non-existing file was made
!     30/11/1999  Extra messages to logging file when file are closed
!     03/01/2000  IQ_START replaced by IQ_LOCUS
!     12/01/2001  Output parameter IGRID added
!                 igrid=0: a proper grid exists or has been made, and will be read
!                      =1: grid file does not exist
!                      =2: grid file exists, but it is incorrect
!      8/08/2002  Upgrade to release 4.0
!     15/08/2002  Bug fixed ininitialisation of igrid
!     19/08/2002  header extended with parameter IQ_INTERP
!     20/08/2002  wave number array replaced by sigma array in grid file
!     22/08/2002  Extra i/o check when reading BQF file
!     23/08/2002  retrieve number of point on locus from BQF file
!     09/09/2002  aqfile and bqfile 5 units for depth
!     10/09/2002  new algorithm for coding depth
!                 Test added to avoid rereading of last read/generated BQF file
!     08/10/2002  Output to test file made conditional
!     05/09/2003  Water depth for creating and testing BQF file DSTEP dependend
!     09/09/2003  Bug fixed in assigning IGRID=0 when BQF still in memory
!     13/09/2003  When BFQ incorrupt, it is deleted and a new one is created
!                 Bug fixed in setting of s_depth  when iq_disp==1
!     04/07/2025  Remove labelled statements
!
!  1. Purpose:
!
!     Control of interaction grid administration
!
!  2. Method
!
!  3. Parameters used
!
integer, intent(in)  :: itask
integer, intent(out) :: igrid
!
!  4. Error messages
!
!  5. Called by:
!
!     XNL_INIT
!     Q_SEARCHGRID
!
!  6. Subroutines used
!
!     Q_STACK
!     Q_ERROR
!     Q_MAKEGRID
!
!  7. Remarks
!
!     The generation of the database file depend on the control varaible of IQ_MAKE
!     if IQ_MAKE==1, make a grid when needed
!                 2, always make grid
!                 3, make a grid and stop, useful for test purposes
!
!     The maximum number of points on the locus, as stored in the BQF file
!     is read from the header and stored in the variable NLOCUS
!
!  8. Structure
!
!     Make header of grid file
!     Construct name of grid file
!     Check existence of grid file
!     if grid file exists
!       read header
!       check header
!       read first data block
!       check first data block
!       - directions
!       - wave numbers
!       - depth
!       set status of grid file
!     else
!       set status of grid file
!     end if
!
!     set status of generating/reading grid file
!
!     if make new grid
!       compute grid parameters
!       write grid parameters to file
!     else
!       read grid parameters from file
!     end if
!
!
!  9. Switches
!
! 10. Source code
!-------------------------------------------------------------------------------
!     Local variables
!
integer iaz,ikz,jaz,jkz                ! counters for checking header of BQF file
integer iz_geom,iz_disp,iz_cple        ! values as read in BQF file
integer naz                            ! number of directions in BQF file
integer nkz                            ! number of wave numbers in BQF file
integer idep,jdep                      ! coding for depth in BQF file
!
logical lbqf                           ! flag for existence of BQF file
real s_depth                           ! (stepped) depth
real q_depth_saved                     ! save input water depth, needed after call to Q_MAKEGRID
real z_depth                           ! water depth in BQF file
real, allocatable :: z_ad(:),z_sig(:)  ! directions and radian frequencies of grid in BQF file
integer ierr,iuerr                     ! error variables
!------------------------------------------------------------------------------
!
call q_stack('+q_ctrgrid')
!
!  echo input arguments
!
!
q_depth_saved = q_depth
!
!  generate header of BQF file
!
q_header = '000000000000000000000'
!           123456789012345678901
!                    1         2
write(q_header,'(3i3.3,6i2.2)') naq,nkq,nlocus0,&
&  iq_grid,iq_geom,iq_disp,iq_cple,iq_locus,iq_interp
!
if(iq_prt>=2) then
  write(luq_prt,'(2a)')    'Q_CTRGRID: header info:',trim(q_header)
  write(luq_prt,'(a,3i5)') 'Q_CTRGRID: naq nkq nlocus0:',naq,nkq,nlocus0
  write(luq_prt,'(a,3i3)') 'Q_CTRGRID: iq_grid,iq_geom,iq_disp:',iq_grid,iq_geom,iq_disp
  write(luq_prt,'(a,3i3)') 'Q_CTRGRID: iq_cple,iq_locus,iq_interp:',iq_cple,iq_locus,iq_interp
end if
!
!------------------------------------------------------------------------------
! construct name of grid file
!
if(iq_disp==1) then
  bqname = 'quad99999.bqf'
  s_depth = q_maxdepth
!
elseif(iq_disp==2) then
!
!---------------------------------------------------------------------------------------------
! generate code for actual depth
!---------------------------------------------------------------------------------------------
  idep = int(q_depth/q_dstep+0.5)
  jdep = idep*int(10.*q_dstep)
  jdep = max(1,jdep)
  jdep = min(99999,jdep)
!
  s_depth = real(idep)*q_dstep
!
!
  bqname = 'quad00000.bqf'
  write(bqname(5:9),'(i5.5)') min(int(q_maxdepth*10),jdep)
!
else
  call q_error('e','DISPER','Incorrect value for IQ_DISP')
  write(luq_err,'(a,i4)') 'IQ_DISP=',iq_disp
  call q_stack('-q_ctrgrid')
  return
end if
!
!
!-------------------------------------------------------------------------------------------
!  Compare LASTQUADFILE with bqname
!  if equal skip reading of BQF file, including checks of header
!-------------------------------------------------------------------------------------------
!
if(lastquadfile==bqname) then
  if(iq_screen>0) write(iscreen,'(2a)')   'Q_CTRGRID: Rereading of bqfile skipped: ',lastquadfile
  igrid = 0
  call q_stack('-q_ctrgrid')
  return
end if
!-------------------------------------------------------------------------------------------
if(iq_prt >= 2) then
  write(luq_prt,'(2a)') 'Q_CTRGRID: Header line of grid file:',trim(q_header)
  write(luq_prt,'(2a)') 'Q_CTRGRID: Name of BINARY grid file:',trim(bqname)
end if
!------------------------------------------------------------------------------
!
!  check if binary data file exists
!
call z_fileio(bqname,'OU',iufind,luq_bqf,iuerr)   ! binary quadruplet file
!
if(iq_prt >= 2) write(luq_prt,'(2a,2x,2i4)') &
& 'Q_CTRGRID:  bqname:',trim(bqname),luq_bqf,iuerr
!
if(itask==2 .and. iq_make==2) luq_bqf=-1
!
!  if the file exists,
!     read header information
!     check header of file
!  end
!
!  If header is incorrect, set flag IQ_GRID to TRUE for generating new grid
!
if(luq_bqf > 0 .and. iuerr ==0) then
  if(iq_prt >= 2) then
    write(luq_prt,'(2a)')   'Q_CTRGRID: Binary grid file detected: ',trim(bqname)
    write(luq_prt,'(a,i4)') 'Q_CTRGRID: Connected to unit:',luq_bqf
  end if
!
!
! grid file exists, unless proven otherwise
!---------------------------------------------------------------------------------
!
  lq_grid = .false.
  igrid   = 0
  read(luq_bqf,iostat=ierr) r_header
  if(ierr/=0) then
    call q_error('w','READBQF','Read error for header in BQF file')
    write(luq_err,'(a)') 'BQF file deleted'
    call z_fileio(bqname,'DU',iufind,luq_bqf,iuerr)   ! binary quadruplet file
    igrid = 3
    lq_grid = .true.
  else
    read(r_header,'(6x,i3)') nlocus
!
  end if
!-----------------------------------------------------------------------------
!   check header of grid file
!-----------------------------------------------------------------------------
!
  if(trim(r_header)/=trim(q_header).and. .not.lq_grid) then
    lq_grid = .true.
    igrid   = 2
    if(iq_prt >=2) then
      write(luq_prt,'(a,1x,a)') &
&     'Q_CTRGRID: Header in binary quad file         :',trim(r_header)
      write(luq_prt,'(a,1x,a)') &
&     'Q_CTRGRID: Expected header of binary quad file:',trim(q_header)
      write(luq_prt,'(a)') 'Q_CTRGRID: The file headers disagree'
      write(luq_prt,'(a)') 'Q_CTRGRID: A new grid will be generated'
    end if
  end if
!------------------------------------------------------------------------------
!  check other parts of binary grid file
!
  if(.not.lq_grid) then
    read(luq_bqf) naz,nkz
    allocate (z_sig(nkz),z_ad(naz))
    read(luq_bqf) z_sig
    read(luq_bqf) z_ad
    read(luq_bqf) iz_geom,iz_disp,iz_cple
    read(luq_bqf) z_depth
!
    if(iq_prt >=2) then
      write(luq_prt,'(a)')    'Q_CTRGRID: Contents of BQF file'
      write(luq_prt,'(2a)')   'Q_CTRGRID: Header:',trim(r_header)
      write(luq_prt,'(a,i4)') 'Q_CTRGRID: NK:',nkz
      write(luq_prt,'(a,i4)') 'Q_CTRGRID: NA:',naz
    end if
  end if
!---------------------------------------------------------------------------------------
! check spectral interaction grid and depth for consistency
!---------------------------------------------------------------------------------------
  if(.not. lq_grid) then
    do iaz = 1,naz
      if(abs(q_ad(iaz)-z_ad(iaz)) > 0.01) then
        write(luq_prt,'(a)') 'Q_CTRGRID: Directions do not agree'
        do jaz=1,naz
          write(luq_prt,'(1x,a,i4,2f10.3)') 'iaz q_ad z_ad:',jaz,q_ad(jaz),z_ad(jaz)
        end do
        lq_grid = .true.
        igrid = 2
        exit
      end if
    end do
  end if
!
  if(.not. lq_grid) then
    do ikz = 1,nkz
      if(abs(q_sig(ikz)-z_sig(ikz)) > 0.01) then
        write(luq_prt,'(a)') 'Q_CTRGRID: Wave numbers do not agree'
        do jkz=1,nkz
          write(luq_prt,'(1x,a,i4,2f10.3)') 'ikz q_k z_sig:',jkz,q_sig(jkz),z_sig(jkz)
        end do
        lq_grid = .true.
        igrid = 2
        exit
      end if
    end do
  end if
!
!  compare water depths
!
  if(abs(z_depth-s_depth) > 0.09 .and. iq_disp > 1 .and. .not. lq_grid) then
    write(luq_prt,'(a)') 'Q_CTRGRID: Water depths do not agree'
    write(luq_prt,'(a,2f16.2)') 'Q_CTRGRID: q_depth z_depth:',q_depth,z_depth
    lq_grid = .true.
    igrid = 2
  end if
!
  if(lq_grid) then
    close(luq_bqf)
    if(iq_log >= 1) write(luq_log,'(a)') 'Q_CTRGRID: Existing BQF-file invalid, it will be closed'
  end if
!
else
  lq_grid = .true.
  igrid = 1
end if
!------------------------------------------------------------------------------
if(itask==1) then
  if(luq_bqf>0) call z_fclose(luq_bqf)
  if (allocated(z_ad)) deallocate(z_ad,z_sig)
  call q_stack('-q_ctrgrid')
  return
end if
!-----------------------------------------------------------------------------
!  if lq_grid==true  a new grid has to be generated
!                    if not, read the grid information into memory
!  or iq_make==2     always make an interaction grid
!  or iq_make==3     as 2, plus stop after making grid
!
if(lq_grid .or. iq_make==2 .or. iq_make==3) then
!
  if(luq_bqf>0) call z_fclose(luq_bqf)
  call z_fileio(bqname,'UU',iufind,luq_bqf,iuerr)   ! binary quadruplet file
!
  if(iq_log >= 1) then
    write(luq_log,*)
    write(luq_log,'(a)') 'Q_CTRGRID: New grid will be generated'
    write(luq_log,'(a,a)') 'Q_CTRGRID: Name of BQF file:',trim(bqname)
    write(luq_log,'(a,i4)') 'Q_CTRGRID: '//trim(bqname)//' connected to :',luq_bqf
  end if
!
  if(iq_screen >= 1) write(iscreen,'(2a)') &
& 'Q_CTRGRID: Generating wave number grid for quadruplet interactions: ',trim(bqname)
!
  q_depth = s_depth
  call q_makegrid
  q_depth = q_depth_saved
!
  if(iq_err /=0) then
    lastquadfile = 'quad_err_.bqf'
    if (allocated(z_ad)) deallocate(z_ad,z_sig)
    call q_stack('-q_ctrgrid')
    return
  end if
!
  igrid = 0
!
  close(luq_bqf)
!
  if(iq_log >=1) then
    write(luq_log,'(a,i4)') 'Q_CTRGRID: '//trim(bqname)//' disconnected from:',luq_bqf
  end if
!
  if(iq_screen >=1) write(iscreen,'(a)') 'Q_CTRGRID: Grid generation completed succesfully'
!----------------------------------------------------------------------------------------
!
!  check of header and spectral grid succesfull
!  such that data can be read from BQF file
!----------------------------------------------------------------------------------------
!
else
  if(iq_screen >= 1) write(iscreen,'(2a)') 'Q_CTRGRID: Reading existing grid: ',trim(bqname)
  if(iq_prt >= 1)    write(luq_prt,'(2a)')  'Q_CTRGRID: Existing grid will be read:',trim(bqname)
  if(iq_log >= 1)    write(luq_log,'(2a)')  'Q_CTRGRID: Existing grid will be read:',trim(bqname)
!
  read(luq_bqf) quad_nloc
  read(luq_bqf) quad_ik2
  read(luq_bqf) quad_ia2
  read(luq_bqf) quad_ik4
  read(luq_bqf) quad_ia4
  read(luq_bqf) quad_w1k2
  read(luq_bqf) quad_w2k2
  read(luq_bqf) quad_w3k2
  read(luq_bqf) quad_w4k2
  read(luq_bqf) quad_w1k4
  read(luq_bqf) quad_w2k4
  read(luq_bqf) quad_w3k4
  read(luq_bqf) quad_w4k4
  read(luq_bqf) quad_zz
!
  lastquadfile = bqname
!
  close(luq_bqf)
!

end if
!
if (allocated(z_ad)) deallocate(z_ad,z_sig)
!
call q_stack('-q_ctrgrid')
!
return
end subroutine
!------------------------------------------------------------------------------
!>
!> @brief Compute scaling factor for nonlinear transfer in finite depth.
!>
!> @details Compute mean wave number km.
!>
!>  Compute scale factor based on parameterized function of (km*d)
!>  according to Herterich and Hasselmann
!>  and parameterisation from WAM model.
!>
!> @param[in]   n       Number of sigma-values.
!> @param[in]   sigma   Number of directions.
!> @param[in]   angle   N(nsig,nang) Action density.
!> @param[in]   nsig    Sigma values.
!> @param[in]   nang    Directions in (radians).
!> @param[in]   depth   Depth (m).
!> @param[in]   grav    Gravitational acceleration.
!> @param[out]  q_dfac  Scale factor.
!>
!> @author  Gerbrant van Vledder  @date 23-Aug-2002
!>

subroutine q_dscale(n,sigma,angle,nsig,nang,depth,grav,q_dfac)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 23 Aug. 2002
!   +---+ |   |  Release: 5.0
!         +---+
!
use serv_xnl4v5
implicit none
!
!  0. Update history
!
!      Date        Modification
!
!      25/02/1999  Initial version
!       2/12/1999  Result modified if total energy <= 0
!                  Cosmetic changes
!      13/08/2002  Upgrade to release 4.0
!      23/09/2002  Mean wave number multiplied by 0.75
!
!  1. Purpose:
!
!     Compute scaling factor for nonlinear transfer in finite depth
!
!  2. Method
!
!     Compute mean wave number km
!
!     Compute scale factor based on parameterized function of (km*d)
!     according to Herterich and Hasselmann
!     and parameterisation from WAM model
!
!
!  3. Interface parameter list:
!
! Type          I/O     Name           Description
!-------------------------------------------------------------------------
integer, intent (in) :: nsig          ! Number of sigma-values
integer, intent (in) :: nang          ! Number of directions
real, intent(in)     :: n(nsig,nang)  ! N(nsig,nang) Action density
real, intent(in)     :: sigma(nsig)   ! sigma values
real, intent(in)     :: angle(nang)   ! directions in (radians)
real, intent(in)     :: depth         ! Depth (m)
real, intent(in)     :: grav          ! Gravitational acceleration
real, intent(out)    :: q_dfac        ! scale factor
!
!  4. Error messages
!
!  5. Called by:
!
!     XNL_MAIN
!
!  6. Subroutines used
!
!     x_wnumb
!     z_steps
!     q_stack
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!     local variables
!
real w          ! radian frequency
real kk         ! local wave number
real sqkk       ! square root of local wave number
real dnn        ! summation quantity
real kms        ! mean wave number
real kd         ! depth*mean wave number product
real sum0       ! summation variable for total energy
real sumk       ! summation variable for wave number
real delta      ! directional step, in radians
!
integer isig    ! counter over sigma loop
integer iang    ! counter over direction loop
!
! functions
!!!real z_wnumb    ! function to compute wave number
!
! temporary data
!
real dsigma(nsig) ! step size of sigma array, used for integration
!------------------------------------------------------------------------------
!
call q_stack('+q_dscale')
!
call z_steps(sigma,dsigma,nsig)   !  compute step size of sigma's
delta = angle(2)-angle(1)         !  compute directional step (radians)
!
sum0 = 0.
sumk = 0.
!
!  compute sums for total energy andwave number
!
do isig = 1,nsig
  w    = sigma(isig)
  kk   = z_wnumb(w,depth,grav)   ! compute wave number for given sigma,depth
  sqkk = sqrt(kk)
  do iang=1,nang
    dnn  = n(isig,iang)*dsigma(isig)*delta
    sum0 = sum0 + dnn
    sumk = sumk + 1./sqkk*dnn
  end do
end do
!
!  compute mean wave number and scale factor based
!  on the WAM approximation
!
if(sum0 > 0) then
  kms = (sum0/sumk)**2
  kd = max(0.5,0.75*kms*depth)
  q_dfac = 1+5.5/kd*(1.-5./6.*kd)*exp(-5./4.*kd)
!  pause
else
  kms = 0.
  kd  = 0.
  q_dfac = 1.
end if
!
call q_stack('-q_dscale')
!
return
end subroutine
!------------------------------------------------------------------------------

!>
!> @brief Error handling routine.
!>
!> @details Produces a warning to an error
!>  that has occured prints the error message and print
!>  module stack to trace the origin of the error.
!>
!> @param[in] err_type Type of error.
!> @param[in] err_name Reference to error message.
!> @param[in] err_msg  Optional additional error message.
!>
!> @author  Gerbrant van Vledder  @date 8-Aug-2002
!>

subroutine q_error(err_type,err_name,err_msg)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update 8 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
use m_fileio
implicit none
!
!  0. Update history
!
!     0.01  22/06/1999   Initial version
!     0.02  20/07/1999   Error message included
!     0.03  24/09/1999   Full message read from file Q_ERROR.TXT
!                        input argument ERR_NAME added
!     0.04  13/10/1999   Reading of multiple lines in Q_ERROR.TXT file
!     0.05  26/11/1999   Layout modified
!     0.06  30/11/1999   Extra output added, also to screen
!     4.01  08/08/2002   Upgrade to release 4
!
!  1. Purpose:
!
!     Error handling routine, produces a warning to an error
!     that has occured prints the error message and print
!     module stack to trace the origin of the error/
!
!  3. Parameter list:
!
!Type         I/O            Name           Description
!------------------------------------------------------------------------------
character(len=1), intent(in)   :: err_type   ! type of error
!                                              w or W: Warning or non-terminating error
!                                              e or E: terminating error
character(len=*), intent(in) :: err_name     !  reference to error message
character(len=*), intent(in) :: err_msg      !  Optional additional error message
!
!  4. Error messages
!
!  5. Called by:
!
!     All q_** subroutines
!
!  6. Subroutines used
!
!  7. Remarks
!
!     The reference to an error message is stored in the
!     string ERR_NAME. For each error number an associated
!     error is given.
!
!     No call is made to subroutine q_trace to avoid
!     infinite recursion
!
character(len=80) qline ! Input line from file with error messges
integer ntext           ! number of text line
integer iend            ! indicator for end of line
integer iutxt           ! unit number for text file
integer iuerr           ! indicator for error
integer j_stack         ! counter in printing stack
integer ispace          ! indicates that first character of line is space
!
call z_fileio(trim(qbase)//'.err','UF',iufind,luq_err,iuerr)   ! error messages
!
! logging of unit number
!
if(iq_log >= 1) write(luq_log,'(a,i4)') &
& 'Q_ERROR: '//trim(qbase)//'.ERR connected to unit:',luq_err
!
!  write general information, when the first error or
!
if(iq_warn ==0 .and. iq_err==0)  then
  write(luq_err,'(a)') q_version
  write(luq_err,'(a)')'--------------------------------------------------'
end if
!
!  check type of error
!
if(index('wW',err_type) > 0) then
  iq_warn = iq_warn + 1
  write(luq_err,'(a,i4)') 'Warning or non-terminating error:',iq_warn
  write(luq_err,'(a,a)')  'Name of error:',trim(err_name)
!
elseif(index('eE',err_type) > 0) then
  iq_err = iq_err + 1
  write(luq_err,'(a,i4)') 'Terminating error:',iq_err
  write(luq_err,'(a,a)')  'Name of error:',trim(err_name)
  write(*,'(1x,a,i4)') 'Terminating error:',iq_err
  write(*,'(1x,a,a)')  'Name of error:',trim(err_name)
end if
!
!  search explanation of error message in the file
!  QF_ERROR, set in XNL_INIT
!
ntext = len_trim(err_name)
!
if(ntext > 0) then
  call z_fileio(qf_error,'OF',iufind,luq_txt,iutxt)
!
  if(iutxt < 0) then
    if(iq_log > 0) write(luq_log,'(3a)') &
&   'Q_ERROR: File ',trim(qf_error),' does not exist in current directory'
!
  else
    if(iq_log >= 1) write(luq_log,'(a,i4)') &
&   'Q_ERROR: File Q_ERROR.TXT connected to unit:',luq_txt
    iend=0
!
!   scan all lines in the text file with error messages
!
    do while (iend==0)
      read(luq_txt,'(a)',iostat=iend) qline
      if(iend==0) then
!
!  check code word exists in text file
!
        if(qline(1:ntext) == err_name(1:ntext)) then
          write(luq_err,*)
          write(luq_err,'(a)') 'Explanation of error, and recommended action'
          write(luq_err,'(a)') '--------------------------------------------'
          write(luq_err,'(a)') trim(qline)
!
!  read following lines until end of file or a non-space in column 1
!
          ispace = 1
          do while (ispace ==1)
            read(luq_txt,'(a)',iostat=iend) qline
!
!  check conditions
!
            if(iend==0) then
              if(qline(1:1) == ' ') then
                write(luq_err,'(a)') trim(qline)
              else
                ispace = 0
              end if
            else
              ispace = 0
            end if
          end do
        end if
      end if
    end do
!
!  close text file with error messages
!
    close(luq_txt)
    if(iq_log >= 1) write(luq_log,'(3a,i4)') &
&   'Q_ERROR: File ',trim(qf_error),'  disconnected from unit:',luq_txt
  end if
end if
!
if(len_trim(err_msg) > 0) then
  write(luq_err,*)
  write(luq_err,'(a)') 'Additional message from point of occurrence:'
  write(luq_err,'(a)') trim(err_msg)
  write(luq_err,*)
end if
!
!  print stack of subroutines to trace the location where the
!  error occurred
!
write(luq_err,'(a)') 'Trace of error'
write(luq_err,'(a)') '--------------'
do j_stack=1,iq_stack
  write(luq_err,'(1x,i4,2x,a)') j_stack,trim(cstack(j_stack))
end do
!
write(luq_err,*)
!
if(iq_warn > 10) stop 'Too many warnings'
!
return
end subroutine
!------------------------------------------------------------------------------
!>
!> @brief Initializing module for quadruplets and setting default settings.
!>
!> @details Conversion of power of spectral tail from E(f) to N(k) using the
!>  following relations:
!>
!> @verbatim
!>       E(f) ~ f^qf_tail
!>
!>       N(k) ~ k^qk_tail
!>
!>       qk_tail = qf_tail/2 -1
!>
!>    See also Note 13 of G.Ph. van Vledder
!> @endverbatim
!>
!> @author  Gerbrant van Vledder  @date 25-Sep-2002
!>

subroutine q_init
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 25 Sep. 2002
!   +---+ |   |  Release: 5.0
!         +---+
!
! do not use m_xnldata
use m_fileio
use m_constants
use serv_xnl4v5
implicit none
!--------------------------------------------------------------------------------
!  0. Update history
!
!     25/02/1999 Initial version
!     13/10/1999 Error handling improved
!     18/10/1999 Test output to MATCHK.GRD added
!     21/10/1999 Extra output to MATCHK.GRD, iaref=1 for circle grids
!     01/11/1999 Allocatable arrays Q_XK and Q_SK added
!     14/02/2001 Version ready for WAVEWATCH III
!      8/08/2002 Release 4.
!     16/08/2002 Group velocity computed
!     22/08/2002 First and last used defined direction accounted for
!     11/09/2002 Call of Q_ALOC moved to higher level, viz. XNL_INIT
!                q_kpow initialized
!     25/09/2002 User defined directions used in the case of a sector grid
!
!  1. Purpose:
!
!     Initializing module for quadruplets
!     and setting default settings
!
!  2. Method
!
!     Conversion of power of spectral tail from E(f) to N(k) using the following
!     relations:
!
!       E(f) ~ f^qf_tail
!
!       N(k) ~ k^qk_tail
!
!       qk_tail = qf_tail/2 -1
!
!     See also Note 13 of G.Ph. van Vledder
!
!  3. Parameter list:
!
!     Name    I/O  Type  Description
!
!
!  4. error meassage
!
!  5. Called by
!
!     XNL_INIT
!
!  6. Subroutines used
!
!     Q_STACK
!     Z_CMPCG
!     Z_STEPS
!     Z_WNUMB
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
!     /S Enable subroutine tracing
!
! 10. Source code
!------------------------------------------------------------------------------------------
!     Local variables
!
integer iaq,ikq    ! counters for loops over directions and wave numbers
real ff            ! frequency
!!!real z_wnumb       ! service function to compute wave number
!
!------------------------------------------------------------------------------
!
call q_stack('+q_init')
!
! set general settings
!
! convert power of E(f) f^qf_tail to power of N(k) k^qk_tail
! See Note 13 of G.Ph. van Vledder
!
qk_tail = (qf_tail-2.)/2. ! power of spectral tail, of N(k)
!
if(iq_prt >=2) then
  write(luq_prt,*)
  write(luq_prt,'(a,f6.1)') 'Q_INIT:  E(f)_tail: ',qf_tail
  write(luq_prt,'(a,f6.1)') 'Q_INIT:  N(k)_tail: ',qk_tail
end if
!
! set absolute and relative accuracies
!
eps_q   = 0.001           ! absolute accuracy for check of q==0
eps_k   = 1.e-5           ! absolute accuracy for equality check of k
rel_k   = 0.001           ! relative accuracy for equality check of k
!
sk_max = 50.              ! set maximum waver number
wk_max = real(nkq+0.9999) ! set maximum wave number index
!
! compute frequency and wave number grid
! assume that frequencies are always geometrically spaced,
! in the case of deep water this also holds for the wave numbers
!
q_ffac = (fqmax/fqmin)**real(1./(nkq-1.))         ! geometric spacing factor of frequencies
!
ff = fqmin                                        ! set minimum frequency
!
if(iq_prt>=2) then
  write(luq_prt,*)
  write(luq_prt,'(a)') 'Basic wave numbers, frequencies'
end if
!
do ikq=1,nkq                                       ! Generate wave number dependent variables
  q_f(ikq)    = ff                                 ! Frequency
  q_sig(ikq)  = ff*2.*pi                           ! Radian frequency
  q_k(ikq)    = z_wnumb(q_sig(ikq),q_depth,q_grav) ! compute wave number
  q_kpow(ikq) = (q_k(1)/q_k(ikq))**7.5             ! used in filtering
  ff          = ff*q_ffac                          ! Increase frequency
!
  call z_cmpcg(q_sig(ikq),q_depth,q_grav,q_cg(ikq))
  if(iq_prt >= 2) then
    write(luq_prt,'(a,i4,3f10.5,e12.4)') 'Q_INIT: ikq f sigma k k^p:', &
&    ikq,q_f(ikq),q_sig(ikq),q_k(ikq),q_kpow(ikq)
  end if
end do
!
! compute characteristics of extended k-array
!
if(iq_prt>=2) then
  write(luq_prt,*)
  write(luq_prt,'(a)') 'Extended wave numbers and spacing'
end if
!
do ikq=0,nkq
  if(ikq==0) then
    q_xk(ikq) = 0.
    q_sk(ikq) = q_k(1)
  elseif(ikq==nkq) then
    q_xk(ikq) = q_k(ikq)
    q_sk(ikq) = sk_max
  else
    q_xk(ikq) = q_k(ikq)
    q_sk(ikq) = q_k(ikq+1) - q_k(ikq)
  end if
!
end do
!
!
kqmin = q_k(1)
kqmax = q_k(nkq)
q_kfac = (kqmax/kqmin)**real(1./(nkq-1))  ! this value makes only sense in the
                                          ! case of deep water, IQ_DISP==1
!
! compute step size of frequency grids and wave number grid
!
call z_steps(q_f,  q_df,  nkq)           ! step size of frequencies
call z_steps(q_sig,q_dsig,nkq)           ! step size of radian frequencies
call z_steps(q_k,  q_dk,  nkq)           ! step size of wave numbers
!
if(iq_prt >= 2) then
  write(luq_prt,*)
  write(luq_prt,'(a)') 'Q_INIT: Additional information'
  write(luq_prt,'(a,f8.1)')  'Q_depth (m):',q_depth
  write(luq_prt,'(a,i3)')    'Number of frequencies:',nkq
  write(luq_prt,'(a,f8.4)')  'Geometric f-spacing factor:',q_ffac
  write(luq_prt,'(a,f8.4)')  'Geometric k-spacing factor:',q_kfac
  write(luq_prt,'(a,2f8.3)') 'fmin fmax (Hz):',fqmin,fqmax
  write(luq_prt,'(a,2f8.3)') 'kmin kmax (Hz):',kqmin,kqmax
  write(luq_prt,*)
!
  write(luq_prt,*) '     i      f         df       sig      dsig       k         dk         cg'
!
  do ikq=1,nkq
    write(luq_prt,'(1x,i4,7f10.4)') &
 &  ikq,q_f(ikq),q_df(ikq),q_sig(ikq),q_dsig(ikq),q_k(ikq),q_dk(ikq),q_cg(ikq)
  end do
end if
!
! =============== D I R E C T I O N S ===============================================
!
! the directions in the array ANGLE are running from 1 to NAQ
! for a sector definition the middle direction has index IAREF
!
!  compute index IAREF of middle wave direction for sector grids
!
if(iq_grid ==1 .or. iq_grid==2) then
  iaref = (naq/2)+1
elseif(iq_grid==3) then
  iaref = 1
end if
!
if(iq_prt >= 2) write(luq_prt,'(a,i4)') &
&  'Q_INIT: Index of first direction for reference:',iaref
!
!  set loops indices
!
if(iq_grid==1) then    ! symmetric sector
  iaq1 = iaref
  iaq2 = naq
!
! non-symmetric sector and full circle
!
elseif(iq_grid==2 .or. iq_grid==3) then
  iaq1 = 1
  iaq2 = naq
end if
!
if(iq_prt >= 2) write(luq_prt,'(a,2i4)') &
&  'Q_INIT: Range of indices for loop over directions:',iaq1,iaq2
!
!  generate directions, given in degrees
!
q_sector = 0.5*(abs(q_dird1) + abs(q_dird2))
!
if(iq_grid==1 .or. iq_grid==2) then    ! define symmetric sector
  q_deltad = 2.*q_sector/real(naq-1.)  ! delta in degrees
  q_ang1 = -q_sector                   ! degrees
  q_ang2 =  q_sector                   ! degrees
  if(iq_prt>0) write(luq_prt,'(a)') 'Q_INIT: take care of q_dird1 and check if sector is OK'
!
elseif(iq_grid==3) then                ! full sector
  q_deltad = 360./real(naq)            ! degrees
  q_ang1 = 0                           ! degrees
  q_ang2 = 360.-q_delta                ! degrees
end if
!
q_delta = q_deltad*dera                ! directional step in radians
ncirc   = 2.00001*pi/q_delta           ! number of directions on circle
!
if(iq_prt >= 2) then
  write(luq_prt,'(a,3f10.3)')     'Q_INIT: d(1),d(n),dsector:',q_dird1,q_dird2,q_sector
  write(luq_prt,'(a,f6.2,a)')     'Q_INIT: Angular step     :',q_deltad,' degrees'
  write(luq_prt,'(a,2f8.2,i4,a)') 'Q_INIT: ang1 ang2 nang   :',q_ang1,q_ang2,naq,' degrees'
  write(luq_prt,'(a,i4)')         'Q_INIT: #Angles on circle:',ncirc
  write(luq_prt,*)
end if
!
!  generate directions arrays, given in degrees and radians
!
do iaq=1,naq
  q_ad(iaq) = q_ang1 + q_deltad*(iaq-1.)
  q_a(iaq)  = q_ad(iaq)*dera
  if(iq_prt >= 2) then
    write(luq_prt,'(a,i4,f10.4,f10.2)') 'Q_INIT: iaq q_a q_ad:',iaq,q_a(iaq),q_ad(iaq)
    if(iaq==naq) write(luq_prt,*)
  end if
end do
!
!  set loop indices for generation of grid
!  for sector grids and circle grids
!
if(iq_grid==1 .or. iq_grid==2) then
  iag1  = iaref
  iag2  = naq
!
!  circle grid
!
elseif(iq_grid==3) then
  iag1 = 1
  iag2 = naq/2+1
end if
!
iamax = iag2-iag1+1
!-------------------------------------------------------------------------
!
!
call q_stack('-q_init')
!
return
end subroutine
!
!------------------------------------------------------------------------------
!>
!> @brief Set-up grid for computation of loci.
!>
!> @details Generate data file with basic loci for computation of
!>  nonlinear quadruplet interactions. The loci are computed by the
!>  C++ routine Q_MAKEGRID_CPP (xnl4v5_grid.cpp).
!>
!> @author  Gerbrant van Vledder  @date 10-Jun-2003
!>

subroutine q_makegrid
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 10 June 2003
!   +---+ |   |  Release: 5.0
!         +---+
!
! do not use m_xnldata
use m_constants
implicit none
!
!  0. Update history
!
!     25/02/1999  Initial version
!     11/10/1999  Error handling improved; Bugs fixed when w1=w3
!     12/10/1999  Storage modified and non-geometric option included
!     16/10/1999  Equation for computing address of 2d array simplified
!     21/10/1999  Range of precomputed grid added to data file
!     22/10/1999  Renaming of some indices
!     25/10/1999  Header with grid info extended
!     12/11/1999  Output format modified of data to GRD file, adapted
!                 for use on UNIX systems at WES
!     08/12/1999  Interface with A_CMPLOC extended
!     28/12/1999  Routine A_CMPLOC renamed to Q_CMPLOC
!     03/01/2000  IQ_START replaced by IQ_LOCUS
!     05/01/2000  Interface with Q_CMPLOC modified
!     08/02/2000  Output to LUQLOC made conditional
!     09/08/2002  Name changed from Q_GRIDV1 to Q_MAKEGRID
!                 Upgrade to release 4.0
!     15/08/2002  Bug fixed in indexing bins below lowest wave number
!     20/08/2002  Sigma written to QUAD file, instead of wave numbers
!     22/08/2002  Data along locus compacted, elimate zero's
!     10/09/2002  Upgrade to release 5
!                 Value of LASTQUADFILE set
!     10/06/2003  Output to GRD file always without compacting
!     04/07/2025  Remove labelled statements
!     01/12/2026  Computation of the grid moved to C++ (Q_MAKEGRID_CPP,
!                 xnl4v5_grid.cpp), QUAD arrays initialized to zero
!
!  1. Purpose:
!
!     Set-up grid for computation of loci
!
!     Generate data file with basic loci for computation of
!     nonlinear quadruplet interactions
!
!  2. Method
!
!     The loci of all (k1,k3) combinations, and the indices, weights and
!     factors of the QUAD arrays are computed by the C++ routine
!     Q_MAKEGRID_CPP (former routines Q_CMPLOCUS, Q_LOCPOS, Q_POLAR2,
!     Q_LOC_W1W3, Q_MODIFY, Q_SYMMETRY and Q_WEIGHT of this module, and
!     Z_ROOT2, Z_INTP1, Z_POLYAREA and Y_GAULEG of serv_xnl4v5.f90).
!     Errors are reported here as before by the former routines.
!
!  3. Parameter list:
!
!     Name    I/O  Type  Description
!
!  4. Error messages
!
!  5. Called by:
!
!     Q_CTRGRID
!
!  6. Subroutines used
!
!     Q_STACK
!     Q_ERROR
!     Q_MAKEGRID_CPP (C++, xnl4v5_grid.cpp, declared in xnl4v5_grid.h)
!
!  7. Remarks
!
!     All QUAD arrays are set to zero (QUAD_NLOC to -1) by Q_MAKEGRID_CPP
!     before the computation, so that the entries that are not computed are
!     defined in the BQF file. Test, screen and trace output inside the
!     loops (IQ_TEST, IQ_SCREEN, IQ_TRACE) is no longer produced.
!
!     Kept as in the former Q_MODIFY (possible bug): for an interpolation
!     error, the messages of Z_INTP1 are written to LUQ_ERR before Q_ERROR
!     opens the error file. If the error file was not opened before, this
!     write fails or goes to an unnamed file, depending on IUFIND.
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!     Local variables
!
integer nztot1,nztot2        ! total number of zero and non-zero points on locus
integer i                    ! counter
!
logical lwrite   ! indicator if binary interaction grid has been written successfully
logical failed   ! indicates if the calculation failed
!
type(xnl_grid_settings) :: settings   ! settings of Q_MAKEGRID_CPP
type(xnl_grid_status)   :: status     ! result of Q_MAKEGRID_CPP
!
character(len=7), parameter :: intp_name(7) = (/ 'x_loc  ', 'y_loc  ', &
&  'x_loc  ', 'y_loc  ', 's_loc  ', 'jac_loc', 'cp_loc ' /)
!-------------------------------------------------------------------------------
call q_stack('+q_makegrid')
!
! initializations
!
lwrite  = .false.
!
!  settings of the computation of the interaction grid
!
settings%nkq        = nkq
settings%naq        = naq
settings%iaref      = iaref
settings%iag1       = iag1
settings%iag2       = iag2
settings%iq_geom    = iq_geom
settings%iq_disp    = iq_disp
settings%iq_cple    = iq_cple
settings%iq_locus   = iq_locus
settings%iq_mod     = iq_mod
settings%iq_lump    = iq_lump
settings%iq_gauleg  = iq_gauleg
settings%iq_compact = iq_compact
settings%iq_sym     = iq_sym
settings%nlocus0    = nlocus0
settings%mlocus     = mlocus
settings%mkq        = size(quad_nloc,1)
settings%maq        = size(quad_nloc,2)
settings%klocus     = size(quad_zz,3)
settings%iq_err     = iq_err
settings%q_depth    = q_depth
settings%q_grav     = q_grav
settings%sqrtg      = sqrtg
settings%pi         = pi
settings%dera       = dera
settings%rade       = rade
settings%eps_q      = eps_q
settings%wk_max     = wk_max
settings%qk_tail    = qk_tail
settings%q_ang1     = q_ang1
settings%q_deltad   = q_deltad
settings%q_kfac     = q_kfac
settings%kqmin      = kqmin
settings%q_sk_max   = q_sk(nkq)
!-------------------------------------------------------------------------------------
!  compute the interaction grid for all combinations of k1 and k3
!-------------------------------------------------------------------------------------
call q_makegrid_cpp(settings, q_k, q_ad, quad_nloc, quad_ik2, quad_ia2,     &
&  quad_ik4, quad_ia4, quad_w1k2, quad_w2k2, quad_w3k2, quad_w4k2,          &
&  quad_w1k4, quad_w2k4, quad_w3k4, quad_w4k4, quad_zz, status)
!
nlocus = status%nlocus
nztot1 = status%nztot1
nztot2 = status%nztot2
failed = status%error /= 0
!
!  report errors as the former routines Q_CMPLOCUS, Q_LOCPOS and Q_MODIFY
!
select case(status%error)
case(1,2)
  call q_stack('+q_cmplocus')
  call q_stack('+q_locpos')
  if(status%error == 1) then
    call q_error('e','Start kb','Too many iterations needed')
  else
    call q_error('e','Start ka','Too many iterations needed')
  end if
  call q_stack('-q_locpos')
  call q_stack('-q_cmplocus')
case(3)
  call q_stack('+q_cmplocus')
  call q_error('e','LOCUS','Severe problem in POLAR2')
  write(luq_err,'(a)') 'Q_CMPLOCUS: ratio > 1.5'
  call q_stack('-q_cmplocus')
case(4)
  call q_stack('+q_modify')
  do i=1,7
    if(status%intp(i) > 0) write(luq_err,*) 'Z_INTP1 '//trim(intp_name(i))//', ierr=',status%intp(i)
  end do
  iq_err = iq_err + 1
  call q_error('e','INTER','Problem in interpolation process')
  call q_stack('-q_modify')
case(6)
  call q_error('e','MEMORY','Number of points on locus larger than KLOCUS')
end select
!
if (.not. failed) then
  !------------------------------------------------------------------------------
  !  Write locus information to binary file
  !------------------------------------------------------------------------------
  !
  write(luq_bqf) q_header
  !
  !------------------------------------------------------------------------------
  ! spectral interaction grid
  !------------------------------------------------------------------------------
  !
  write(luq_bqf) naq,nkq
  write(luq_bqf) q_sig
  write(luq_bqf) q_ad
  write(luq_bqf) iq_geom,iq_disp,iq_geom
  write(luq_bqf) q_depth
  !
  !------------------------------------------------------------------------------
  ! interaction grid
  !------------------------------------------------------------------------------
  !
  write(luq_bqf) quad_nloc
  write(luq_bqf) quad_ik2
  write(luq_bqf) quad_ia2
  write(luq_bqf) quad_ik4
  write(luq_bqf) quad_ia4
  write(luq_bqf) quad_w1k2
  write(luq_bqf) quad_w2k2
  write(luq_bqf) quad_w3k2
  write(luq_bqf) quad_w4k2
  write(luq_bqf) quad_w1k4
  write(luq_bqf) quad_w2k4
  write(luq_bqf) quad_w3k4
  write(luq_bqf) quad_w4k4
  write(luq_bqf) quad_zz
  !
  !
  lwrite = .true.
  lastquadfile = bqname
  !
  if(iq_screen >= 1 .and. iq_test>=1) write(iscreen,'(2a)') 'q_makegrid: LASTQUADFILE: ',lastquadfile
end if
!
! check if BQF file has been written succesfully
! if not, deleted both the AQFILE and BQFILE
!
if(.not. lwrite) then
  close(luq_bqf,status='delete')
  if(iq_log > 0) then
    write(luq_log,*)
    write(luq_log,*) 'Q_MAKEGRID: Grid files ',trim(aqname),' and ',trim(bqname),' deleted'
    write(luq_log,*) 'Q_MAKEGRID: Since an error occurred during the generation'
    write(luq_log,*) 'Q_MAKEGRID: of the interaction grid'
  end if
end if
!-------------------------------------------------------------------------------
!  write statistics of compacting to print file
!
if(iq_prt >=1) then
  if(iq_compact==0) nztot1 = nztot2
  write(luq_prt,'(a,i10)') 'Total number of points on loci        :',nztot2
  write(luq_prt,'(a,i10)') 'Total number of stored points on locus:',nztot1
  write(luq_prt,'(a,i10)') 'Total number of zero points on locus  :',nztot2-nztot1
  write(luq_prt,'(a,f8.2)') 'Reduction factor (%):',real(nztot2-nztot1)/real(nztot2)*100.
end if
!
call q_stack('-q_makegrid')
!
return
end subroutine
!-----------------------------------------------------------------------------------
!>
!> @brief Set settings for computing the nonlinear interactions.
!>
!> @details Set optimal basic settings.
!>  Set some settings based on the value of IQUAD.
!>
!>  Based on the value of IQUAD a number of settings are preset.
!>  In the case the file [qbase].CFG exists, this file
!>  is analyzed and possibly some settings are reset.
!>
!> @param[in] iquad Indicator for a specific choice of settings
!>                  for computing the nonlinear interactions.
!>
!> @author  Gerbrant van Vledder  @date 16-Jun-2003
!>

subroutine q_setconfig(iquad)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 16 June 2003
!   +---+ |   |  Release: 5.0
!         +---+
!
! do not use m_xnldata
use m_fileio
use serv_xnl4v5
!--------------------------------------------------------------------------------
!
implicit none

!
!  0. Update history
!
!     20/07/1999  Initial version
!     11/10/1999  Option iq_geom added, consistency checks added
!     15/10/1999  Option iq_trf added, keyword TRANSF
!     02/11/1999  Close(LUQCFG) added, implicit none added
!     08/12/1999  Option IQ_MOD added
!     24/12/1999  Extra output when *.cfg does not exist, and IQ_PRT=1
!     08/02/2000  Error message included for IQUAD
!     12/05/2002  Triplet settings added
!     08/08/2002  Upgrade to release 4
!     19/08/2002  Inclusion of various test option and interpolation
!     22/08/2002  Switch to compact data included
!     09/09/2002  Parameter q_dstep added
!     11/09/2002  Parameter qf_frac added
!     26/05/2003  Parameter iq_lump added
!     04/06/2003  Parameter IQ_INT renamed IQ_INTEG
!                 Switch IQ_GAULEG added
!     11/06/2003  name changed from Q_SETCFG to Q_SETCONFIG
!                 Parameter IQ_SPACE removed
!     13/06/2003  Set test output, from XNL_INIT
!     16/06/2003  Switch IQ_SYM added
!     09/09/2003  Variable ID_FACMAX added
!     04/07/2025  Remove labelled statements
!
!  1. Purpose:
!
!     Set settings for computing the nonlinear interactions
!     set optimal basic settings
!     Set some settings based on the value of IQUAD
!
!  2. Method
!
!     Based on the value of IQUAD a number of settings are preset
!     In the case the file [qbase].CFG exists, this file
!     is analyzed and possibly some settings are reset
!
!  3. Parameter list:
!
!Type, I/O               Name      Description
!--------------------------------------------------------------------------
integer, intent(in) ::   iquad   ! Indicator for a specific choice of
!                                  settings for computing the nonlinear
!                                  interactions
!  4. Error messages
!
!  5. Called by:
!
!     XNL_INIT
!
!  6. Subroutines used
!
!  7. Remarks
!
!     IF no valid value for iquad is given, a default choice is
!     specified
!
!     The various options of the setting are specified in the general quads module
!
!  8. Structure
!
!  9. Switches
!
!     /S Enable subroutine tracing
!
! 10. Source code
!--------------------------------------------------------------------------------
! Local variables
!
integer iend               ! indicator for end of file
integer iuerr              ! error status of file io
character(len=10) cpar     ! character parameter
real rpar                  ! real parameter
!--------------------------------------------------------------------------------
!
call q_stack('+q_setconfig')
!--------------------------------------------------------------------------------
! default settings, which always work
!--------------------------------------------------------------------------------
nlocus0    = 30           ! Preferred number of points along locus
id_facmax  = 2            ! Factor for depth search in Q_SEARCHGRID
iq_filt    = 1            ! switch filtering on
iq_gauleg  = 0            ! No Gauss-Legendre interpolation
iq_locus   = 2            ! polar method, constant step with adaptive stepping
iq_lump    = 0            ! lumping disabled
iq_make    = 1            ! make grid at each new run
iq_mod     = 1            ! Modify spacing to equidistant spacing of points along locus
iq_compact = 1            ! Do not (yet) compact data along locus
iq_interp  = 1            ! bi-linear interpolation
iq_lump    = 0            ! no lumping of coefficient along locus
iq_search  = 0            ! No search is carried out for nearest quad grid
iq_sym     = 1            ! Activate symmetry reduction
!--------------------------------------------------------------------------------
!  set settings for special or test purposes
!--------------------------------------------------------------------------------
iq_trf     = 0            ! No output of transformed loci
iq_t13     = 0            ! No test output of T13 integration
!-------------------------------------------------------------------------------
! set filtering values for retricting integration space
!-------------------------------------------------------------------------------
qf_krat = 2.5             ! maximum ratio between wave numbers k1 and k3
qf_dmax = 75.0            ! difference in degrees between k1 and k3
qf_frac = 0.1             ! fraction of maximum energy density
!
q_sector = 120.           ! set size of half-plane direction sector (120)
!------------------------------------------------------------------------------
!
! Set specific parameter depending on IQUAD
!
!------------------------------------------------------------------------------
! deep water test version
!
if(iquad==1) then
  iq_geom   = 0            ! apply geometric scaling (Geometric scaling is disabled)
  iq_dscale = 0            ! no depth scaling
  iq_disp   = 1            ! deep water
  iq_cple   = 1            ! Webb's coupling coefficient
!
! 'deep' water computation and HH/WAM depth scaling
!
elseif(iquad==2) then
  iq_geom   = 0            ! apply geometric scaling
  iq_dscale = 1            ! put depth scaling on
  iq_disp   = 1            ! deep water
  iq_cple   = 1            ! Webb's coupling coefficient
!
!  full finite depth computation of interactions
!
elseif(iquad==3) then
  iq_dscale = 0            ! no depth scaling
  iq_disp   = 2            ! finite depth dispersion relation
  iq_geom   = 0            ! no geometric scaling
  iq_cple   = 2            ! finite depth coupling coefficient of H&H
else
  if(iq_screen>0) write(iscreen,'(a,i4)') 'Q_SETCONFIG: iquad=',iquad
  call q_error('e','IQUAD','No valid value of iquad has been given, default settings')
  write(luq_err,'(a,i4)') 'Q_SETCONFIG: Value of IQUAD:',iquad
  call q_stack('-q_setconfig')
  return
end if
!-------------------------------------------------------------------------------------------------
!
!----------------------------------------------------------------------------------
! check if the configuration exists,
! and if so, override the settings
!----------------------------------------------------------------------------------
!
call z_fileio(trim(qbase)//'.cfg','OF',iufind,luq_cfg,iuerr)
if(luq_cfg > 0) then
  if(iq_log >= 1) then
    write(luq_log,*)
    write(luq_log,'(a)') 'Q_SETCONFIG: Configuration file '//trim(qbase)//'.cfg has been found'
    write(luq_log,'(a,i4)') 'Q_SETCONFIG: '//trim(qbase)//'.cfg connected to :',luq_cfg
  end if
!
  iend = 0
!
  do while (iend==0)
    read(luq_cfg,*,iostat=iend) cpar,rpar
!
    call z_upper(cpar) ! Convert string to upper case
!
    if(iend==0) then   ! process the command
!
      if(trim(cpar)=='DEPTH')    q_depth  = rpar
      if(trim(cpar)=='DSTEP')    q_dstep    = rpar
      if(trim(cpar)=='F_DMAX')   qf_dmax  = rpar
      if(trim(cpar)=='F_KRAT')   qf_krat  = rpar
      if(trim(cpar)=='F_FRAC')   qf_frac  = rpar
      if(trim(cpar)=='FMIN')     fqmin    = rpar
      if(trim(cpar)=='FMAX')     fqmax    = rpar
      if(trim(cpar)=='NLOCUS')   nlocus0    = int(rpar)
      if(trim(cpar)=='SECTOR')   q_sector   = rpar
!
      if(trim(cpar)=='GEOM') then
        iq_geom  = int(rpar)
        if(iq_geom==1) then
          iq_geom=0
          if(iq_screen>0) write(iscreen,'(a)') 'Q_SETCONFIG: geometric scaling disabled'
          if(iq_prt>=1)   write(luq_prt,'(a)') 'Q_SETCONFIG: geometric scaling disabled'
        end if
      end if
      if(trim(cpar)=='COMPACT')  iq_compact = int(rpar)
      if(trim(cpar)=='COUPLING') iq_cple    = int(rpar)
      if(trim(cpar)=='DISPER')   iq_disp    = int(rpar)
      if(trim(cpar)=='FILT')     iq_filt    = int(rpar)
      if(trim(cpar)=='GAULEG')   iq_gauleg  = int(rpar)
      if(trim(cpar)=='GRID')     iq_grid    = int(rpar)
      if(trim(cpar)=='INTEG')    iq_integ   = int(rpar)
      if(trim(cpar)=='INTERP')   iq_interp  = int(rpar)
      if(trim(cpar)=='LOCUS')    iq_locus   = int(rpar)
      if(trim(cpar)=='LOGGING')  iq_log     = int(rpar)
      if(trim(cpar)=='LUMPING')  iq_lump    = int(rpar)
      if(trim(cpar)=='MAKE')     iq_make    = int(rpar)
      if(trim(cpar)=='MODIFY')   iq_mod     = int(rpar)
      if(trim(cpar)=='PRINT')    iq_prt     = int(rpar)
      if(trim(cpar)=='PRINT')    iq_prt     = int(rpar)
      if(trim(cpar)=='SCREEN')   iq_screen  = int(rpar)
      if(trim(cpar)=='SEARCH')   iq_search  = int(rpar)
      if(trim(cpar)=='SYM')      iq_sym     = int(rpar)
      if(trim(cpar)=='T13')      iq_t13     = int(rpar)
      if(trim(cpar)=='TEST')     iq_test    = int(rpar)
      if(trim(cpar)=='TRACE')    iq_trace   = int(rpar)
      if(trim(cpar)=='TRANSF')   iq_trf     = int(rpar)
      if(trim(cpar)=='XDIA')     iq_xdia    = int(rpar)
    end if
  end do
!
  close(luq_cfg)
!
  if(iq_log >= 1) write(luq_log,'(a,i4)') &
& 'Q_SETCONFIG: '//trim(qbase)//'.cfg disconnected from :',luq_cfg
!
else
!  iq_prt = 1
  if(iq_log >= 1) then
    write(luq_log,*)
    write(luq_log,'(a)') 'Q_SETCONFIG: Configuration file '//trim(qbase)//'.CFG has not been found'
  end if
end if
!
call q_stack('-q_setconfig')
!
return
end subroutine
!------------------------------------------------------------------------------
!>
!> @brief Search nearest valid grid, read grid file and scale factor.
!>
!> @details Using the actual water depth all possible interaction grids are
!>  checked in upward and downward direction.
!>
!> @param[in]  depth  Depth for which grid file must be found.
!> @param[out] igrid  Status of grid checking.
!>
!> @author  Gerbrant van Vledder  @date  9-Sep-2003
!>

subroutine q_searchgrid(depth,igrid)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 9 September 2003
!   +---+ |   |  Release: 5.03
!         +---+
!
! do not use m_xnldata
implicit none
!------------------------------------------------------------------------------
!  0. Update history
!
!     Version  Date    Modification
!
!     20/08/2002  Initial version
!     29/08/2002  Write statements made conditionsl
!      5/09/2003  Search algorithm improved
!     09/09/2003  factor ID_FACMAX introduced and extra test output created
!                 Input water depth saved for output
!     04/07/2025  Remove labelled statements
!
!  1. Purpose:
!
!     Search nearest valid grid, read grid file and scale factor
!
!  2. Method
!
!     Using the actual water depth
!     all possible interaction grids are checked
!     in upward and downward direction
!
!  3. Parameters used
!
real, intent(in)     :: depth  !  depth for which grid file must be found
integer, intent(out) :: igrid  !  status of grid checking
!                                 ==0: a proper grid exists
!                                 ==1: grid file does not exist
!                                 ==2: grid file exists, but it is incorrect
!                                 ==3: read error in accessing grid information
!
!  4. Error messages
!
!  5. Called by:
!
!     Q_XNL4V4
!
!  6. Subroutines used
!
!     Q_CTRGRID
!     Q_STACK
!
!  7. Remarks
!
!
!  8. Structure
!
!
!  9. Switches
!
! 10. Source code
!---------------------------------------------------------------------------
!     Local variables
!
integer id        ! counter
integer idepth    ! integer depth
integer id_upper  ! upper limit of search
integer id_lower  ! lower limit of depth search
!
real d_lower      ! lower valid depth
real d_upper      ! upper valid depth
real r_lower      ! ratio with lower valid depth
real r_upper      ! ratio with upper valid depth
real s_depth      ! target depth in m, saved in this variable
real dfac1,dfac2  ! depth scale factors
real eps          ! accuracy
!------------------------------------------------------------------------------
!
call q_stack('+q_searchgrid')
!
eps = 0.0001
!
!------------------------------------------------------------------------------
!  check if a depth exists for current grid
!------------------------------------------------------------------------------
!
!
q_depth = depth + eps

call q_ctrgrid(1,igrid)
!
!
if(igrid==0) then
  if(iq_screen>=1) write(iscreen,'(a)') 'Q_SEARCHGRID: grid accepted, read whole database'
!
  call q_ctrgrid(2,igrid)
  !
  !  restore water depth
  q_depth = s_depth
  call q_stack('-q_searchgrid')
  return
end if
!
! save depth for which nearest grid file is to be found
!
s_depth  = depth
idepth   = int(s_depth*10+eps)
id_lower = int(q_mindepth*10+eps)
id_upper = int(q_maxdepth*10+eps)
!
id_upper = min(id_facmax*idepth,id_upper)
!
!  set 'not found' condition
!
d_lower = -1.
d_upper = -1.
!
!------------------------------------------------------------------------------
! search downwards until a valid grid is found
!------------------------------------------------------------------------------
!
do id = idepth-1,id_lower,-1
  q_depth = real(id)/10.+eps

  call q_ctrgrid(1,igrid)


  if(igrid==0) then
    d_lower = q_depth
    exit
  end if
end do
!
!------------------------------------------------------------------------------
!  seach upwards until a valid grid is found
!------------------------------------------------------------------------------
!
do id = idepth+1,id_upper
  q_depth = real(id)/10.+eps


  call q_ctrgrid(1,igrid)


  if(igrid==0) then
    d_upper = q_depth
    exit
  end if
end do
if(iq_prt>=1) write(luq_prt,*)
!------------------------------------------------------------------------------
!
!  determine nearest grid
!------------------------------------------------------------------------------
!
if(d_lower > 0) then
  r_lower = s_depth/d_lower
else
  r_lower = -1.
end if
!
if(d_upper > 0) then
  r_upper = d_upper/s_depth
else
  r_upper = -1.
end if
!
if(iq_prt>=1) then
  write(luq_prt,'(a,3f8.2)') 'Q_SEARCHGRID: d_lower d_target d_upper      :',d_lower,s_depth,d_upper
  write(luq_prt,'(a,2f8.2)') 'Q_SEARCHGRID: r_lower r_upper               :',r_lower,r_upper
end if
!------------------------------------------------------------------------------
!  select nearest valid grid
!------------------------------------------------------------------------------
if(r_lower>0 .and. r_upper>0) then
  if(r_lower < r_upper) then
    q_depth = d_lower
  else
    q_depth = d_upper
  end if
!
elseif(r_lower > 0 .and. r_upper <0 ) then
  q_depth = d_lower
elseif(r_lower < 0 .and. r_upper > 0) then
  q_depth = d_upper
else
  call q_error('e','SEARCHGRID','No valid nearest grid could be found')
  !
  !  restore water depth
  q_depth = s_depth
  call q_stack('-q_searchgrid')
  return
end if
!
!-----------------------------------------------------------------------------------------------
! compute depth scaling factors
!------------------------------------------------------------------------------
!
call q_dscale(a,q_sig,q_a,nkq,naq,s_depth,q_grav,dfac1)
call q_dscale(a,q_sig,q_a,nkq,naq,q_depth,q_grav,dfac2)
!
q_scale = dfac1/dfac2
!
if(iq_prt>=1) then
  write(luq_prt,'(a,2f8.4)') 'Q_SEARCHGRID: target and nearest scale factors:',dfac1,dfac2
  write(luq_prt,'(a,f8.4)')  'Q_SEARCHGRID: compound scale factor           :',q_scale
end if
!
!  Read BQF for nearest valid water depth
!
call q_ctrgrid(2,igrid)
if(iq_prt>=2) then
  write(luq_prt,'(a,f12.2)') 'Q_SEARCHGRID: Q_CTRGRID called with depth:',q_depth
  write(luq_prt,'(a,i4)') 'Q_SEARCHGRID: igrid of nearest grid operation:',igrid
end if
!
!  restore water depth
!
q_depth = s_depth
!
call q_stack('-q_searchgrid')
!
return
end subroutine
!-----------------------------------------------------------------
!>
!> @brief Subroutine has automatically been written by MODULE5.
!>
!> @details Source code options:S.  Do not use m_xnldata.
!>
!> @author  Gerbrant van Vledder  @date 15-Sep-2003
!>

subroutine q_setversion
!-----------------------------------------------------------------
! do not use m_xnldata
!-----------------------------------------------------------------
! This subroutine has automatically been written by MODULE5
! Author: Gerbrant van Vledder
!
q_version ='GurboQuad  Version: 5.03 Build: 59 Date: 2003/09/15 [S]'
!
! Source code options:S
!
return
end subroutine
!------------------------------------------------------------------------------
!>
!> @brief Add or remove mod_name name from module stack.
!>
!> @details Mod_name must be preceeded by a '+' , '-'.
!>
!>  The module name is pushed to the stack when preceeded by '+'
!>  and removed if mname starts with '-'.
!>
!>  In case an error is active,the module name is not removed
!>  from the stack if mname starts with a '-'.  The module is
!>  always removed from the stack if mname starts with '!'.
!>
!> @param[in] mod_name Module name.
!>
!> @author  Gerbrant van Vledder  @date 11-Jun-2003
!>

subroutine q_stack(mod_name)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 11 June 2003
!   +---+ |   |  Release: 5
!         +---+
!
! do not use m_xnldata
use m_fileio
implicit none
!
!
!  0. Update history
!
!     20/07/1999  Initial version
!     13/10/1999  Error handling improved
!     08/08/2002  Upgrade to release 4
!     11/06/2003  Extra check on output to print or test file
!     04/07/2025  Remove labelled statements
!
!  1. Purpose:
!
!     Add or remove mod_name name from module stack
!
!  2. Method
!
!     mod_name must be preceeded by a '+' , '-'
!     The module name is pushed to the stack when preceeded by '+'
!     and removed if mname starts with '-'.
!     In case an error is active,the module name is not removed
!     from the stack if mname starts with a '-'.The module is
!     always removed from the stack if mname starts with '!'.
!
!
!  3. Parameter list:
!
!Type           I/O          name          description
!-------------------------------------------------------
character(len=*), intent(in) :: mod_name    ! module name
!
!  4. Error messages
!
!  5. Called by
!
!     All q_** routines
!
!  6. Subroutines used
!
!     q_error
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!-------------------------------------------------------------------------------------
character(len=1) mod_task       ! task to do
integer mod_len                 ! length of mod_name
!
!!\A
if(iq_trace > 0) then
  if(iq_prt>0)  write(luq_prt,'(2a)') 'TRACE -> ',trim(mod_name)
  if(iq_test>0) write(luq_tst,'(2a)') 'TRACE -> ',trim(mod_name)
  if(iq_screen >= 2) write(iscreen,'(2a)') 'TRACE -> ',trim(mod_name)
end if
!
!  split MOD_NAME in two parts
!
!        MOD_TASK '+','-'
!
mod_len  = len_trim(mod_name)
mod_task = mod_name(1:1)
sub_name = mod_name(2:mod_len)
!
if(mod_task(1:1) == '+') then
  iq_stack = iq_stack + 1
!
  if(iq_stack > mq_stack) then
    call q_error('e','STACKMAX',' ')
    return
  else
    cstack(iq_stack) = mod_name(2:mod_len)
  end if
!------------------------------------------------------------------------
!  remove name from stack
!------------------------------------------------------------------------
elseif(mod_task(1:1) == '-') then
!
  if(mod_name(2:mod_len) == cstack(iq_stack)) then
    iq_stack = iq_stack - 1
  else
    write(luq_err,'(a)') 'Module name:',mod_name
    call q_error('e','STACKNAME',' ')
    return
  end if
else
  call q_error('e','STACKCALL',' ')
end if
!
return
end subroutine
!------------------------------------------------------------------------------
!>
!> @brief Write summary of GurboQuad settings to print file.
!>
!> @details Based on the value of IQUAD a number of settings are preset.
!>  In the case the file [qbase].CFG exists, this file is analyzed and
!>  possibly some settings are reset.
!>
!> @author  Gerbrant van Vledder  @date 16-Jun-2003
!>

subroutine q_summary
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 16 June 2003
!   +---+ |   |  Release: 5.0
!         +---+
!
! do not use m_xnldata
use m_fileio
use serv_xnl4v5
!--------------------------------------------------------------------------------
!
implicit none

!
!  0. Update history
!
!     11/06/2003  Initial version
!                 Parameter iq_space removed
!     16/06/2003  Switch IQ_SYM added
!     04/07/2025  Remove labelled statements
!
!  1. Purpose:
!
!     Write summary of GurboQuad settings to print file
!
!  2. Method
!
!     Based on the value of IQUAD a number of settings are preset
!     In the case the file [qbase].CFG exists, this file
!     is analyzed and possibly some settings are reset
!
!  3. Parameter list:
!
!Type, I/O               Name      Description
!--------------------------------------------------------------------------
!
!  4. Error messages
!
!  5. Called by:
!
!     XNL_INIT
!
!  6. Subroutines used
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
!     /S Enable subroutine tracing
!
! 10. Source code
!--------------------------------------------------------------------------------
! Local variables
!
!--------------------------------------------------------------------------------
!
call q_stack('+q_summary')
!--------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------------------
!  write summary of settings for computation of quadruplets
!  to print file
!
if (iq_prt > 0) then
  write(luq_prt,*)
  write(luq_prt,'(a)') 'Summary of settings for QUAD computation'
  write(luq_prt,'(a)') '------------------------------------------------'
  write(luq_prt,'(a,i4)')     'Number of wave numbers          :',nkq
  write(luq_prt,'(a,i4)')     'Number of directions            :',naq
  write(luq_prt,'(a,f10.5)')  'Minimum frequency (Hz)          :',fqmin
  write(luq_prt,'(a,f10.5)')  'Maximum frequency (Hz)          :',fqmax
  write(luq_prt,'(a,f10.2)')  'Water depth (m)                 :',q_depth
  write(luq_prt,'(a,i4)')     'Preferred number of locus points:',nlocus0
!
  write(luq_prt,*)
  write(luq_prt,'(a,f10.3)') 'Gravitational acceleration:',q_grav
!  write(luq_prt,'(a,f10.3)') 'Density of water          :',q_rhow
!  write(luq_prt,'(a,f10.2)') 'Power spectral tail E(f)  :',qf_tail
!  write(luq_prt,'(a,f10.2)') 'Power spectral tail N(k)  :',qk_tail
!
  write(luq_prt,*)
  if(iq_type==1) write(luq_prt,'(a)') 'IQUAD = 1: Deep water'
  if(iq_type==2) write(luq_prt,'(a)') 'IQUAD = 2: Deep water & WAM depth scaling'
  if(iq_type==3) write(luq_prt,'(a)') 'IQUAD = 3: Direct finite depth calculation'
  write(luq_prt,*)
!
  write(luq_prt,'(a,f5.2)') 'Step size in m of BQF coding:',q_dstep
  write(luq_prt,*)
!
  if(iq_grid==1) write(luq_prt,'(a)') 'Symmetric sector grid'
  if(iq_grid==2) write(luq_prt,'(a)') 'Non-symmetric sector grid'
  if(iq_grid==3) write(luq_prt,'(a)') 'Non-symmetric full circle grid'
!
  write(luq_prt,*)
  if(iq_compact==0) write(luq_prt,'(a)') 'No compacting of data along locus'
  if(iq_compact==1) write(luq_prt,'(a)') 'Compact data along locus by eliminating zero contributions'
!
  write(luq_prt,*)
  if(iq_dscale==0) write(luq_prt,'(a)') 'No WAM depth scaling'
  if(iq_dscale==1) write(luq_prt,'(a)') 'WAM depth scaling of transfer'
!
  write(luq_prt,*)
  if(iq_screen==0) write(luq_prt,'(a)') 'No output to screen'
  if(iq_screen>=1) write(luq_prt,'(a)') 'Intermediate output to screen'
  if(iq_screen>=2) write(luq_prt,'(a)') 'Intermediate output to screen + subroutine tracing'
  write(luq_prt,*)
!
  write(luq_prt,*)
  if(iq_search==0) write(luq_prt,'(a)') 'No search is carried out for nearest QUAD grid'
  if(iq_search==1) write(luq_prt,'(a)') 'A search is carried out for nearest QUAD grid'
!
  write(luq_prt,*)
  if(iq_gauleg==0) write(luq_prt,'(a)')    'Rectangular integration'
  if(iq_gauleg>0)  write(luq_prt,'(a,i4)') 'Gauss-Legendre integration with N=',iq_gauleg
!
  write(luq_prt,*)
  if(iq_cple==1) write(luq_prt,'(a)') 'Deep water coupling coefficient of Webb'
  if(iq_cple==2) write(luq_prt,'(a)') 'Finite depth coupling coefficient of H&H'
  if(iq_cple==3) write(luq_prt,'(a)') 'Finite depth coupling coefficient of Gorman'
  if(iq_cple==4) write(luq_prt,'(a)') 'Deep water coefficient of Zakharov'
  if(iq_cple==5) write(luq_prt,'(a)') 'Finite depth coefficient of Zakharov'
!
  write(luq_prt,*)
  if(iq_disp==1) write(luq_prt,'(a)') 'Deep water dispersion relation'
  if(iq_disp==2) write(luq_prt,'(a)') 'Finite depth linear dispersion relation'
  if(iq_disp==3) write(luq_prt,'(a)') 'Non linear finite depth dispersion'
!
  write(luq_prt,*)
  if(iq_filt==0) write(luq_prt,'(a)') 'Filtering of quadruplets off'
  if(iq_filt==1) then
     write(luq_prt,'(a)') 'Filtering of quadruplets on'
     write(luq_prt,*)
     write(luq_prt,'(a,f8.2)')  'Maximum ratio of k1 and k3        :',qf_krat
     write(luq_prt,'(a,f8.2)')  'Maximum directional difference    :',qf_dmax
     write(luq_prt,'(a,e12.3)') 'Fraction of maximum energy density:',qf_frac
  end if
!
!  write(luq_prt,*)
!  if(iq_geom==0) write(luq_prt,'(a)') 'Only directional scaling of loci'
!  if(iq_geom==1) write(luq_prt,'(a)') 'Geometric scaling of loci using R-T method'
!
  write(luq_prt,*)
  if(iq_locus==1) write(luq_prt,'(a)') 'Compute locus with polar method with fixed k-step'
  if(iq_locus==2) write(luq_prt,'(a)') 'Compute locus with polar method using adaptive k-step'
  if(iq_locus==3) write(luq_prt,'(a)') 'Compute locus with polar method using geometric k-step'
!
  write(luq_prt,*)
  if(iq_sym==0)  write(luq_prt,'(a)') 'Handling of symmetries disabled'
  if(iq_sym==1)  write(luq_prt,'(a)') 'Handling of symmetries enabled'
!
  write(luq_prt,*)
  if(iq_make==1) write(luq_prt,'(a)') 'Make quadruplet grid when necessary'
  if(iq_make==2) write(luq_prt,'(a)') 'Always make quadruplet grid'
  if(iq_make==3) write(luq_prt,'(a)') 'Stop after generation of quadruplet grid'
!
  write(luq_prt,*)
  if(iq_interp==1) write(luq_prt,'(a)') 'Apply bi-linear interpotion to retrieve action density'
  if(iq_interp==2) write(luq_prt,'(a)') 'Take nearest bin to retrieve action density'
!
  write(luq_prt,*)
  if(iq_lump==0) write(luq_prt,'(a)') 'Lumping of coefficients along locus disabled'
  if(iq_lump>0)  write(luq_prt,'(a)') 'Lumping of coefficients along locus enabled'
!
  write(luq_prt,*)
  if(iq_mod==0) write(luq_prt,'(a)') '?X? Spacing of point along locus as initially computed'
  if(iq_mod==1) write(luq_prt,'(a)') 'Equidistant spacing of points along locus'
!
  write(luq_prt,*)
  if(iq_trace==0) write(luq_prt,'(a)') 'Subroutine tracing disabled'
  if(iq_trace>0)  write(luq_prt,'(a)') 'Subroutine tracing enabled'
!
!
!
!
  write(luq_prt,*)
!
!  if(iq_disp==1 .and. iq_start==2) then
!    write(luqprt,'(a)') 'Start point for locus according to Resio&Tracy'
!  else
!    write(luqprt,'(a)') 'Start point for locus equal to k3'
!  end if
  write(luq_prt,*)
  write(luq_prt,'(a,i4)') 'Level of printed output        :',iq_prt
  write(luq_prt,'(a,i4)') 'Level of logging output        :',iq_log
  write(luq_prt,'(a,i4)') 'Level of test output           :',iq_test
  write(luq_prt,'(a,i4)') 'Level of trace output          :',iq_trace
  write(luq_prt,'(a,i4)') 'Level of transformation output :',iq_trf
  write(luq_prt,'(a)')   '----------------------------------------------'
end if
!
call q_stack('-q_summary')
!
return
end subroutine
!------------------------------------------------------------------------------
!>
!> @brief Compute nonlinear transfer for a given action density spectrum
!>  on a given wave number and direction grid.
!>
!> @details Compute nonlinear transfer in a surface gravity wave spectrum
!>  due to resonant four wave-wave interactions.
!>
!>  Methods: Webb/Resio/Tracy/VanVledder.
!>
!> @param[in] aspec  Action density spectrum as a function of (sigma,theta).
!> @param[in] sigma  Radian frequencies.
!> @param[in] angle  Directions in radians (sector or full circle).
!> @param[in] nsig   Number of radian frequencies.
!> @param[in] nang   Number of directions.
!> @param[in] depth  Water depth in m.
!> @param[out] xnl    Nonlinear quadruplet interaction computed with
!>                      a certain exact method (k,theta).
!> @param[out] diag   Diagonal term for WAM based implicit integration scheme.
!> @param[out] ierr   Error indicator.
!>
!> @author  Gerbrant van Vledder  @date 25-Jun-2003
!>

subroutine q_xnl4v4(aspec,sigma,angle,nsig,nang,depth,xnl,diag,ierr)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 25 June 2003
!   +---+ |   |  Release: 5.0
!         +---+
!
! do not use m_xnldata
use m_constants
use serv_xnl4v5
implicit none
!------------------------------------------------------------------------------
!  0. Update history
!
!     08/01/2000 Initial version
!     12/01/2001 Updated interface
!     13/01/2001 Inclusion of diagonal term
!     14/02/2002 Upgrade to release 4.0, depth added to input
!     20/08/2002 quad depth adapted in the case of WAM-depth scaling
!                then deep water is assumed for conversion of A(sig,theta) -> N(kx,ky)
!                Search option for nearest grid included
!     23/08/2002 Allocation of work arrays set to fixed size
!     11/09/2002 Filtering of energy densities introduced and restructure
!     14/04/2003 Format of test write statement corrected
!     03/05/2003 Computation and output of triplets enabled
!     12/06/2003 Export spectral grid in case of Q_INTEG>1
!     16/06/2003 Switch IQ_SYM included
!                Allocation of dynamic data array's moved to Q_ALLOCATE
!     24/06/2003 Range of loop for IK3 made dependent on value of IQ_SYM
!     25/06/2003 Bug fixed in assigment of contribution of diagonal term
!     04/07/2025 Remove labelled statements
!     25/11/2026 Computation moved to C++ (Q_XNL4V4_CPP, xnl4v5_kernel.cpp)
!
!  1. Purpose:
!
!     Compute nonlinear transfer for a given action density spectrum
!     on a given wave number and direction grid
!
!  2. Method
!
!     Compute nonlinear transfer in a surface gravity wave spectrum
!     due to resonant four wave-wave interactions
!
!     Methods: Webb/Resio/Tracy/VanVledder
!
!
!  3. Parameter list:
!
! Type    I/O          Name               Description
!------------------------------------------------------------------------------
integer,intent(in)  :: nsig             ! number of radian frequencies
integer,intent(in)  :: nang             ! number of directions
real,   intent(in)  :: aspec(nsig,nang) ! Action density spectrum as a function of (sigma,theta)
real,   intent(in)  :: sigma(nsig)      ! radian frequencies
real,   intent(in)  :: angle(nang)      ! directions in radians (sector or full circle)
real,   intent(in)  :: depth            ! water depth in m
real,   intent(out) :: xnl(nsig,nang)   ! nonlinear quadruplet interaction computed with
!                                         a certain exact method (k,theta)
real,   intent(out) :: diag(nsig,nang)  ! Diagonal term for WAM based implicit integration scheme
integer, intent(out) :: ierr          ! error indicator
!
!  4. Error messages
!
!  5. Called by:
!
!     XNL_MAIN
!
!  6. Subroutines used
!
!     Q_STACK
!     Q_INIT
!     Q_CTRGRID
!     Q_SEARCHGRID
!     Q_ERROR
!     Q_XNL4V4_CPP (C++, xnl4v5_kernel.cpp, declared in xnl4v5_kernel.h)
!
!  7. Remarks
!
!     The external action density spectrum is given as N(sigma,dir)
!     The internal action density spectrum is given as N(kx,ky)
!
!     These 2 spectra are conected via the Jacobian transformation
!
!                cg
!     N(kx,ky) = -- N(sig,theta)
!                 k
!
!     The grid is selected, computed or read here. The conversion of the
!     spectrum, the loop over all (k1,k3) combinations (former routines
!     Q_T13V4 and Q_GETLOCUS) and the conversion of the transfer are done
!     by the C++ routine Q_XNL4V4_CPP. Screen output inside the loops
!     (IQ_SCREEN >= 1) is no longer produced.
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
! local variables
!---------------------------------------------------------------------------------------
integer igrid         ! status of grid file
integer icpp          ! return code of Q_XNL4V4_CPP
!
interface
  function q_xnl4v4_cpp(aspec, sigma, nkq, naq, q_depth, q_grav, q_scale,   &
&   q_k, q_dk, q_kpow, q_ad, q_delta, q_deltad, q_kfac, qf_frac, qf_dmax,   &
&   qf_krat, iq_filt, iq_sym, iq_grid, iq_geom, iaq1, iaq2, iaref, iamax,   &
&   quad_nloc, quad_ik2, quad_ia2, quad_ik4, quad_ia4, quad_w1k2, quad_w2k2,&
&   quad_w3k2, quad_w4k2, quad_w1k4, quad_w2k4, quad_w3k4, quad_w4k4,       &
&   quad_zz, mkq, maq, klocus, xnl, diag) bind(c, name="q_xnl4v4_cpp")     &
&   result(icpp)
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: nkq, naq, iq_filt, iq_sym, iq_grid, &
&     iq_geom, iaq1, iaq2, iaref, iamax, mkq, maq, klocus
    real(c_float), value, intent(in) :: q_depth, q_grav, q_scale, q_delta,   &
&     q_deltad, q_kfac, qf_frac, qf_dmax, qf_krat
    real(c_float), intent(in) :: aspec(nkq,naq), sigma(nkq), q_k(nkq),      &
&     q_dk(nkq), q_kpow(nkq), q_ad(naq)
    integer(c_int), intent(in) :: quad_nloc(mkq,maq),                       &
&     quad_ik2(mkq,maq,klocus), quad_ia2(mkq,maq,klocus),                   &
&     quad_ik4(mkq,maq,klocus), quad_ia4(mkq,maq,klocus)
    real(c_float), intent(in) :: quad_w1k2(mkq,maq,klocus),                 &
&     quad_w2k2(mkq,maq,klocus), quad_w3k2(mkq,maq,klocus),                 &
&     quad_w4k2(mkq,maq,klocus), quad_w1k4(mkq,maq,klocus),                 &
&     quad_w2k4(mkq,maq,klocus), quad_w3k4(mkq,maq,klocus),                 &
&     quad_w4k4(mkq,maq,klocus), quad_zz(mkq,maq,klocus)
    real(c_float), intent(out) :: xnl(nkq,naq), diag(nkq,naq)
    integer(c_int) :: icpp
  end function q_xnl4v4_cpp
end interface
!
!------------------------------------------------------------------------------
call q_stack('+q_xnl4v4')
!
! initialisations
!------------------------------------------------------------------------------
ierr = 0              ! error status
diag = 0                ! initialize output diagonal term
!
!
if(iq_type==3) then
  q_depth = depth         ! water depth to be used in computation
else
  q_depth = q_maxdepth
end if
!--------------------------------------------------------------------------
!  generate basic grid of loci and store loci in memory and to datafile
!--------------------------------------------------------------------------
if(iq_screen >= 1) write(iscreen,'(a)') 'Q_XNL4V4: Checking interaction grid '
!
if(iq_search==0 .or. iq_type/=3) then
  call q_init
  call q_ctrgrid(2,igrid)
  if(iq_err /= 0) then
    call q_stack('-q_xnl4v4')
    return
  end if
!
  if(igrid/=0) then
    call q_error('e','NOGRID','No proper grid exists')
    call q_stack('-q_xnl4v4')
    return
  end if
!
  if(iq_make ==3) then
    call q_error('e','MAKEGRID','Only computation of grid')
    call q_stack('-q_xnl4v4')
    return
  end if
!------------------------------------------------------------------------------
!  set overall scale factor resulting from optional SEARCH for nearest grid
!------------------------------------------------------------------------------
!
  q_scale = 1.
!------------------------------------------------------------------------
else
!
!  search nearest valid grid and compute additional WAM scale factor
!  only active when IQ_SEARCH==1 .AND. IQ_TYPE==3
!
  call q_searchgrid(depth,igrid)


  if(igrid/=0) then
    call q_error('e','NOGRID','No proper grid exists')
    call q_stack('-q_xnl4v4')
    return
  end if
!
  if(iq_err /=0) then
    call q_stack('-q_xnl4v4')
    return
  end if
end if
!
!------------------------------------------------------------------------------
!  Conversion of the spectrum A(sigma,theta) -> N(kx,ky), loop over all
!  (k1,k3) combinations and conversion of the transfer N(kx,ky) ->
!  A(sigma,theta) in C++
!------------------------------------------------------------------------------
!
icpp = q_xnl4v4_cpp(aspec, sigma, nkq, naq, q_depth, q_grav, q_scale,       &
&   q_k, q_dk, q_kpow, q_ad, q_delta, q_deltad, q_kfac, qf_frac, qf_dmax,   &
&   qf_krat, iq_filt, iq_sym, iq_grid, iq_geom, iaq1, iaq2, iaref, iamax,   &
&   quad_nloc, quad_ik2, quad_ia2, quad_ik4, quad_ia4, quad_w1k2, quad_w2k2,&
&   quad_w3k2, quad_w4k2, quad_w1k4, quad_w2k4, quad_w3k4, quad_w4k4,       &
&   quad_zz, size(quad_nloc,1), size(quad_nloc,2), size(quad_ik2,3),        &
&   xnl, diag)
!
if(icpp /= 0) then
!
!  Locus address error, reported as before by Q_GETLOCUS (called from
!  Q_T13V4)
!
  call q_stack('+q_t13v4')
  call q_stack('+q_getlocus')
  call q_error('e','MEMORY','Incorrect addres')
  call q_stack('-q_getlocus')
  call q_stack('-q_t13v4')
  call q_stack('-q_xnl4v4')
  return
end if
!
if(iq_screen>=2) write(iscreen,'(a)') 'Q_XNL4V4: Main computation ended'
!
call q_stack('-q_xnl4v4')
!
return
end subroutine
!------------------------------------------------------------------------------
!>
!> @brief Compute cosine of points on locus for given wave number k.
!>
!> @details Explicit polar method, see Van Vledder 2000, Monterey paper.
!>  Optionally using a fixed k-step, geometric k-step or adaptive stepping.
!>
!> @param   k      Wave number along symmetry axis of locus.
!> @returns x_cosk 
!>
!> @author  Gerbrant van Vledder  @date 13-Aug-2002
!>

real function x_cosk(k)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 13 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
use serv_xnl4v5, only: z_wnumb
!
implicit none
!--------------------------------------------------------------------------------
!  0. Update history
!
!     Date        Description
!
!     13/08/2002  Initial version
!     26/11/2026 Computation moved to C++ (X_COSK_CPP, xnl4v5_physics.cpp)
!
!  1. Purpose:
!
!     Compute cosine of points on locus for given wave number k
!
!  2. Method
!
!     Explicit polar method, see Van Vledder 2000, Monterey paper
!     Optionally using a fixed k-step, geometric k-step or adaptive stepping
!
!  3. Parameters used:
!
real, intent(in) :: k  ! wave number along symmetry axis of locus
!
!  4. Error messages
!
!  5. Called by:
!
!     Q_POLAR
!
!  6. Subroutines used:
!
!     Z_WNUMB   computation of wave number
!
!  7. Remarks
!
!     The variables q, pmag and q_depth are accessed from module m_xnldata
!     The variable q_grav is accessed from module m_constants
!
!  8. Structure
!
!  9. Switches
!
!
! 10. Source code
!------------------------------------------------------------------------------
!
x_cosk = x_cosk_cpp(k, q, pmag, iq_disp, q_depth, q_grav)
!
return
end function x_cosk
!------------------------------------------------------------------------------
!>
!> @brief Compute coupling coefficient between a quadruplet of
!>  interacting wave numbers.
!>
!> @param     k1x       X-component of wave number k1.
!> @param     k1y       Y-component of wave number k1.
!> @param     k2x       X-component of wave number k2.
!> @param     k2y       Y-component of wave number k2.
!> @param     k3x       X-component of wave number k3.
!> @param     k3y       Y-component of wave number k3.
!> @param     k4x       X-component of wave number k4.
!> @param     k4y       Y-component of wave number k4.
!> @param     iq_cple   Type of coupling coefficient.
!> @param     depth     Water depth in meters.
!> @param     grav      Gravitational acceleration.
!> @returns   x_cple    
!>
!> @author  Gerbrant van Vledder  @date 10-Sep-2002
!>

real function x_cple(k1x,k1y,k2x,k2y,k3x,k3y,k4x,k4y,iq_cple,depth,grav)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 10 Sept. 2002
!   +---+ |   |  Release: 5.0
!         +---+
!
implicit none
!
!  0. Update history
!
!     25/02/1999  Initial version
!     25/10/1999  Names of some variables modified
!                 type and depth via interface
!     09/08/2002  Upgrade to release 4.0
!     10/09/2002  g included in interface
!     04/07/2025  Remove labelled statements
!     26/11/2026 Computation moved to C++ (X_CPLE_CPP, xnl4v5_physics.cpp)
!
!  1. Purpose:
!
!     Compute coupling coefficient between a quadruplet of
!     interacting wave numbers
!
!  2. Method
!
!
!  3. Parameter list:
!
!     Name    I/O  Type  Description
!
!Type    I/O              Name      Description
!-----------------------------------------------------------------------------
real, intent(in) ::       k1x     !  x-component of wave number k1
real, intent(in) ::       k1y     !  y-component of wave number k1
real, intent(in) ::       k2x     !  x-component of wave number k2
real, intent(in) ::       k2y     !  y-component of wave number k2
real, intent(in) ::       k3x     !  x-component of wave number k3
real, intent(in) ::       k3y     !  y-component of wave number k3
real, intent(in) ::       k4x     !  x-component of wave number k4
real, intent(in) ::       k4y     !  y-component of wave number k4
integer, intent(in) ::    iq_cple !  Type of coupling coefficient
real, intent(in) ::       depth   !  Water depth in meters
real, intent(in) ::       grav    !  Gravitational acceleration
!
!  4. Error messages
!
!  5. Called by:
!
!     Q_CMPLOCUS
!
!  6. Subroutines used
!
!     X_WEBB
!     X_HH
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code:
!-------------------------------------------------------------------------------
!
x_cple = x_cple_cpp(k1x, k1y, k2x, k2y, k3x, k3y, k4x, k4y, &
&   iq_cple, depth, grav)
!
return
end function
!------------------------------------------------------------------------------
!>
!> @brief Compute locus function used for the determination of the
!>  resonance condition.
!>
!> @details Explicit function evaluation.
!>
!> @param    kxx       X-component of wave number.
!> @param    kyy       Y-component of wave number.
!> @returns  x_flocus  
!>
!> @author  Gerbrant van Vledder  @date 9-Aug-2002
!>

real function x_flocus(kxx,kyy)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 9 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
use m_constants
implicit none
!
!  0. Update history
!
!     25/02/1999 Initial version
!     20/07/1999 Bug fixed when IDISP=2
!     09/10/1999 Values of w2 and w4 in double precision
!                to improve accuracy of computation of z
!     09/08/2002 Upgrade to release 4.0
!     26/11/2026 Computation moved to C++ (X_FLOCUS_CPP, xnl4v5_physics.cpp)
!
!  1. Purpose:
!
!     Compute locus function used for the determination of the
!     resonance condition
!
!  2. Method
!
!     Explicit function evaluation
!
!  3. Parameter list:
!
!Type    I/O         Name       Description
!-----------------------------------------------------------
real, intent(in) ::  kxx      !  x-component of wave number
real, intent(in) ::  kyy      !  y-component of wave number
!
!  4. Error messages
!
!
!  5. Called by:
!
!     Q_LOCPOS
!
!  6. Subroutines used
!
!     X_DISPER
!
!  7. Remarks
!
!     if iq_disp not valid, then q_disper = -1
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code:
!-------------------------------------------------------------------------------
!
x_flocus = x_flocus_cpp(kxx, kyy, q, px, py, sqrtg, iq_disp, &
&   q_depth, q_grav)
!
return
end function
!------------------------------------------------------------------------------
!>
!> @brief Compute gradient/Jacobian term for a given point on the locus.
!>
!> @details Explicit expressions for gradient term.
!>  Using expression of Rasmussen (1998).
!>     J = |cg2-cg4|.
!>
!> @param   x2 X-component of wave number k2.
!> @param   y2 Y-component of wave number k2.
!> @param   x4 X-component of wave number k4.
!> @param   y4 Y-component of wave number k4.
!> @returns x_jacobian
!>
!> @author  Gerbrant van Vledder  @date 9-Aug-2002
!>

real function x_jacobian(x2,y2,x4,y4)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 9 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
!% use serv_xnl4v5, only: z_cmpcg
!
implicit none
!
!  0. Update history
!
!     25/02/1999 Initial version
!     12/10/1999 Overflow avoided by checking for argument k*d
!     29/10/1999 Bug fixed in computing finite depth gradient
!     27/12/1999 Factor SQRT(Grav) added
!     01/10/2001 Components of k4 wave number explicitly input
!                New version of function X_GRAD
!     09/08/2002 Computation of Jacobian replace by |cg2-cg4|
!                based on old routine X_GRAD2
!                Upgrade to release 4.0
!     26/11/2026 Computation moved to C++ (X_JACOBIAN_CPP, xnl4v5_physics.cpp)
!
!  1. Purpose:
!
!     Compute gradient/Jacobian term for a given point on the locus
!
!  2. Method
!
!     Explicit expressions for gradient term
!     Using expression of Rasmussen (1998)
!     J = |cg2-cg4|
!
!  3. Parameter list:
!
! Type    I/O        Name    Description
!--------------------------------------------------------------------
real, intent(in) ::  x2   !  x-component of wave number k2
real, intent(in) ::  y2   !  y-component of wave number k2
real, intent(in) ::  x4   !  x-component of wave number k4
real, intent(in) ::  y4   !  y-component of wave number k4
!
!  4. Error messages
!
!  5. Called by:
!
!     Q_CMPLOCUS
!
!  6. Subroutines used:
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code:
!------------------------------------------------------------------------------
!
x_jacobian = x_jacobian_cpp(x2, y2, x4, y4, q_depth, q_grav)
!
return
end function
!------------------------------------------------------------------------------
!>
!> @brief Compute radian frequency for a given wave number and water depth.
!>
!> @details
!> @verbatim
!>  Depending on the value of the parameter iq_disp the radian
!>  wave number is computed as:
!>    1) deep water
!>    2) finite depth linear dispersion relation
!>    3) finited depth non-linear dispersion relation (NOT YET implemented)
!> @endverbatim
!>
!> @param   k         Wave number.
!> @param   d         Water depth in m.
!> @returns x_disper
!>
!> @author  Gerbrant van Vledder  @date 9-Aug-2002
!>

real function x_disper(k,d)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 9 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
implicit none
!
!  0. Update history
!
!     16/02/1999  Initial version
!     25/02/1999  Short cut if kd > 10
!     09/08/2002  Upgrade to release 4.0
!     26/11/2026 Computation moved to C++ (X_DISPER_CPP, xnl4v5_physics.cpp)
!
!  1. Purpose:
!
!     Compute radian frequency for a given wave number and water depth
!
!  2. Method
!
!     Depending on the value of the parameter iq_disp the radian
!     wave number is computed as:
!     1) deep water
!     2) finite depth linear dispersion relation
!     3) finited depth non-linear dispersion relation (NOT YET implemented)
!
!  3. Parameter list:
!
! Type    I/O          Name       Description
!----------------------------------------------------------------------
real, intent(in)   ::   k   !   wave number
real, intent(in)   ::   d   !   water depth in m
!
!  4. Error messages
!
!     if iq_type not valid, then q_disper = -1
!
!  5. Called by:
!
!     Q_CHKRES
!
!  6. Subroutines used
!
!
!  7. Remarks
!
!     Type of dispersion relation is determined by the parameter IQ_DISP:
!
!     IQ_DISP==1  deep water linear disperion relation is used
!              2  finite depth linear dispersion relation is used
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!
x_disper = x_disper_cpp(k, d, iq_disp, q_grav)
!
return
end function
!------------------------------------------------------------------------------
!>
!> @brief Compute locus function along symmetry axis.
!>
!> @details See ALKYON, 1999.
!>
!> @param   k2        Magnitude of wave number k2.
!> @returns x_locus1
!>
!> @author  Gerbrant van Vledder  @date 9-Aug-2002
!>

real function x_locus1(k2)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 9 AUg. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
use m_constants
implicit none
!
!  0. Update history
!
!     Date        Description
!
!     23/11/1999  Initial version
!      9/08/2002  Upgrade to release 4.0
!     26/11/2026 Computation moved to C++ (X_LOCUS1_CPP, xnl4v5_physics.cpp)
!
!  1. Purpose:
!
!     Compute locus function along symmetry axis
!
!  2. Method
!
!     See ALKYON, 1999
!
!  3. Parameter list:
!
!Type   I/O         name    Description
!-------------------------------------------------------
real, intent(in) :: k2   !  Magnitude of wave number k2
!
!  4. Error messages
!
!  5. Called by:
!
!     Q_LOCPOS
!
!  6. Subroutines used
!
!     x_disper
!
!  7. Remarks
!
!     The routine assumes that w1 < w3 or q<0
!     implying that the directions of k2 and P are opposite
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!
x_locus1 = x_locus1_cpp(k2, q, pmag, sqrtg, iq_disp, q_depth, &
&   q_grav)
!
return
end function
!------------------------------------------------------------------------------
!>
!> @brief Compute locus function perpendicluar to symmetry axis.
!>
!> @details See ALKYON, 1999.
!>
!> @param   lambda   
!> @returns x_locus2 
!>
!> @author  Gerbrant van Vledder  @date 9-Aug-2002
!>

real function x_locus2(lambda)
!------------------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Last update: 9 Aug. 2002
!   +---+ |   |  Release: 4.0
!         +---+
!
! do not use m_xnldata
use m_constants
implicit none
!
!  0. Update history
!
!     Date        Description
!
!     23/11/1999  Initial version
!     09/08/2002  Upgrade to release 4.0
!     26/11/2026 Computation moved to C++ (X_LOCUS2_CPP, xnl4v5_physics.cpp)
!
!  1. Purpose:
!
!     Compute locus function perpendicluar to symmetry axis
!
!  2. Method
!
!     See ALKYON, 1999
!
!  3. Parameter list:
!
!     Name    I/O  Type  Description
!
real, intent(in) ::  lambda
!
!  4. Error messages
!
!  5. Called by:
!
!     Q_LOCPOS
!
!  6. Subroutines used
!
!     x_disper
!
!  7. Remarks
!
!     The routine assumes that w1 < w3 or q<0
!     implying that the directions of k2 and P are opposite
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code:
!------------------------------------------------------------------------------
!
x_locus2 = x_locus2_cpp(lambda, q, px, py, kmidx, kmidy, sqrtg, &
&   iq_disp, q_depth, q_grav)
!
return
end function
!
end module
