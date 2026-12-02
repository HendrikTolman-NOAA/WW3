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
!                 01/12/2026  Obsolete routines removed, their computations
!                             are done in C++ (xnl4v5_physics.cpp,
!                             xnl4v5_grid.cpp): X_COSK, X_CPLE, X_FLOCUS,
!                             X_JACOBIAN, X_DISPER, X_LOCUS1, X_LOCUS2 and
!                             their C interfaces, and Q_CHKRES (not called;
!                             possible bug in its documentation: w_i =
!                             g k_i tanh(k_i d) instead of
!                             sqrt(g k_i tanh(k_i d)), the code used X_DISPER)
!                             Module variables used only by these routines
!                             and by the former grid routines removed
!                 01/12/2026  Interfaces of the C++ routines Q_DSCALE_CPP and
!                             Q_CHKCONS_CPP (xnl4v5_main.cpp)
!                 01/12/2026  Configuration in C++ (xnl4v5_config.cpp), BIND(C)
!                             types XNL_CONFIG and XNL_CONFIG_MESSAGE.
!                             Settings IQ_INTEG, IQ_INTERP, IQ_T13, IQ_TRF and
!                             IQ_XDIA removed (never used); bug fixed in the
!                             check of IQ_INTEG (tested IQ_MAKE > 3)
!                 01/12/2026  Q_INIT in C++ (xnl4v5_init.cpp), BIND(C) types
!                             XNL_INIT_SETTINGS and XNL_INIT_RESULT. EPS_K,
!                             REL_K and Q_XK removed (never used)
!                 01/12/2026  Message log for the host model (xnl4v5_messages.cpp):
!                             each warning and error of Q_ERROR is added to the
!                             log, which INSNL2 and W3SNL2 of WW3 print. STOP
!                             after more than 10 warnings removed. DIAG set to
!                             zero for a depth below Q_MINDEPTH
!                 02/12/2026  QUAD arrays owned by C++ (xnl4v5_quad.cpp), module
!                             arrays are contiguous pointers (BIND(C) type
!                             XNL_QUAD_POINTERS)
!                 02/12/2026  Bug fixed in Q_SEARCHGRID: undefined depth and scale
!                             factor for the grid of the target depth
!                 02/12/2026  Grid files in NetCDF-4 (quadNNNNN_bqf.nc), written,
!                             checked and read in C++ (xnl4v5_io.cpp), BIND(C)
!                             type XNL_GRID_HEADER; BQF files (quadNNNNN.bqf),
!                             LUQ_BQF, LUQ_GRD, AQNAME, Q_HEADER and R_HEADER
!                             removed
!                 02/12/2026  No output to files or the screen: all output is
!                             added to the status report (xnl4v5_report.cpp)
!                             with Q_REPORT, the host model writes it. Units
!                             LUQ_ERR, LUQ_FIL, LUQ_INT, LUQ_LOC, LUQ_LOG,
!                             LUQ_PRT, LUQ_TRF, LUQ_TST, LUQ_TXT, LUQ_T13,
!                             ISCREEN and QF_ERROR removed; buffer Q_OUT and
!                             channels XNL_OUT_* added
!------------------------------------------------------------------------------------
use, intrinsic :: iso_c_binding, only: c_int, c_float, c_char, c_ptr, &
&   c_f_pointer
implicit none
!
character(len=60) q_version    !< version string
!
character(len=20) sub_name     !< Name of active subroutine
character(len=20) qbase        !< base name for the configuration file
!
integer iufind  !< Specifies handling of unit numbers, see Z_FILEIO
!
!  unit number for input; the library writes no files (see Q_REPORT)
!
integer luq_cfg  !< user defined configuration
!
!  channels of the output lines of the status report (xnl4v5_report.h),
!  the former output files, and the buffer for the lines (see Q_REPORT)
!
integer, parameter :: xnl_out_log = 1  !< logging (former xnl4v5.log)
integer, parameter :: xnl_out_prt = 2  !< print output (former xnl4v5.prt)
integer, parameter :: xnl_out_tst = 3  !< test output (former xnl4v5.tst)
integer, parameter :: xnl_out_scr = 4  !< screen output (former unit 6)
integer, parameter :: mq_out = 40      !< maximum number of lines of a write
character(len=256) :: q_out(mq_out) = achar(0) !< lines of a write, unused
                                       !< lines start with ACHAR(0)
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
!---------------------------------------------------------------------------------------
!
!
! grid administration
!
character(len=16) bqname       !< name of the grid file, quadNNNNN_bqf.nc (NetCDF)
character(len=16) lastquadfile !< name of the last grid file read or computed
logical lq_grid                !< flag to make (new) interaction grid
!
integer nkq     !< number of wave numbers of quad-grid
integer naq     !< number of angles of quad-grad
integer ncirc   !< number of angles on a full circle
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
integer klocus   !< number of points on locus as stored in quadruplet database
                 !< based on nlocus0, iq_gauleg and iq_lump (without compacting)
                 !< used in Q_ALLOCATE to define size of data arrays
integer nlocus   !< number of points on locus, equal to klocus
!
real kqmin       !< lowest wave number
real kqmax       !< highest wave number
real wk_max      !< maximum weight for wave number interpolation, set in Q_INIT
!
!  the components of the wave numbers k1 to k4, the parameters of the locus
!  (Q, PX, PY, PMAG, KMIDX, KMIDY, ...) and the related variables are kept in
!  C++ (xnl4v5_grid.cpp) since the computation of the grid was moved to C++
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
!  The QUAD arrays are owned by C++ (xnl4v5_quad.cpp) and accessed here through
!  pointers, set in Q_ALLOCATE
!
!
integer, pointer, contiguous :: quad_nloc(:,:)   !< number of points on locus
integer, pointer, contiguous :: quad_ik2(:,:,:)  !< lower wave number index of k2
integer, pointer, contiguous :: quad_ia2(:,:,:)  !< lower direction index of k2
integer, pointer, contiguous :: quad_ik4(:,:,:)  !< lower wave number index of k4
integer, pointer, contiguous :: quad_ia4(:,:,:)  !< lower direction index of k4
real, pointer, contiguous :: quad_w1k2(:,:,:)    !< weight 1 of k2
real, pointer, contiguous :: quad_w2k2(:,:,:)    !< weight 2 of k2
real, pointer, contiguous :: quad_w3k2(:,:,:)    !< weight 3 of k2
real, pointer, contiguous :: quad_w4k2(:,:,:)    !< weight 4 of k2
real, pointer, contiguous :: quad_w1k4(:,:,:)    !< weight 1 of k4
real, pointer, contiguous :: quad_w2k4(:,:,:)    !< weight 2 of k4
real, pointer, contiguous :: quad_w3k4(:,:,:)    !< weight 3 of k4
real, pointer, contiguous :: quad_w4k4(:,:,:)    !< weight 4 of k4
real, pointer, contiguous :: quad_zz(:,:,:)    !< compound product of cple*ds*sym/jac
!
!  The work arrays of the loci (X2_LOC ... WT_K4) are kept in C++
!  (xnl4v5_grid.cpp) since the computation of the grid was moved to C++
!
real, allocatable :: dt13(:)    !< increment along locus
!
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
!
integer id_facmax                   !< Factor for determining range of depth search (Q_SEARCHGRID)
real q_dird1,q_dird2                !< first and last direction of host model (via XNL_INIT) degrees
real q_depth                        !< local water depth in m
real q_maxdepth                     !< maximum water depth, set in XNL_INIT, used in Q_CTRGRID
real q_mindepth                     !< minimum water depth, set in XNL_INIT, used in Q_CTRGRID
real q_scale                        !< additional scale factor resulting from SEARCH for neasrest grid
!
real eps_q                          !< absolute accuracy for check of Q
!
integer iq_stack                    !< Sequence number of stack with subroutine calls
character(len=21) cstack(mq_stack)  !< Stack with module names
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
!  Settings that determine the interaction grid, stored in and checked against
!  the grid files (xnl4v5_io.cpp, structure XnlGridHeader in xnl4v5_io.h)
!
type, bind(c) :: xnl_grid_header
  integer(c_int) :: nkq, naq, nlocus0, klocus, mkq, maq, iq_grid, iq_geom,  &
&   iq_disp, iq_cple, iq_locus, iq_lump, iq_gauleg, iq_mod, iq_compact,      &
&   iq_sym
  real(c_float) :: depth, q_grav, qk_tail
end type xnl_grid_header
!
!  Grid files (NetCDF-4), status: 0 valid, 1 missing, 2 other settings,
!  3 unreadable or write error, 4 library built without NetCDF
!
interface
  integer(c_int) function xnl_grid_file_check_cpp(path, path_length,       &
&   header, sigma, direction_deg, reason, reason_length)                   &
&   bind(c, name="xnl_grid_file_check_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_grid_header
    character(kind=c_char), intent(in) :: path(*)
    integer(c_int), value, intent(in) :: path_length, reason_length
    type(xnl_grid_header), intent(in) :: header
    real(c_float), intent(in) :: sigma(*), direction_deg(*)
    character(kind=c_char), intent(out) :: reason(*)
  end function xnl_grid_file_check_cpp
  integer(c_int) function xnl_grid_file_read_cpp(path, path_length,        &
&   header, sigma, direction_deg, reason, reason_length)                   &
&   bind(c, name="xnl_grid_file_read_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_grid_header
    character(kind=c_char), intent(in) :: path(*)
    integer(c_int), value, intent(in) :: path_length, reason_length
    type(xnl_grid_header), intent(in) :: header
    real(c_float), intent(in) :: sigma(*), direction_deg(*)
    character(kind=c_char), intent(out) :: reason(*)
  end function xnl_grid_file_read_cpp
  integer(c_int) function xnl_grid_file_write_cpp(path, path_length,       &
&   header, sigma, direction_deg, version, version_length, reason,         &
&   reason_length) bind(c, name="xnl_grid_file_write_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_grid_header
    character(kind=c_char), intent(in) :: path(*), version(*)
    integer(c_int), value, intent(in) :: path_length, version_length,      &
&     reason_length
    type(xnl_grid_header), intent(in) :: header
    real(c_float), intent(in) :: sigma(*), direction_deg(*)
    character(kind=c_char), intent(out) :: reason(*)
  end function xnl_grid_file_write_cpp
end interface
!
!  Dimensions of and pointers to the QUAD arrays, which are owned by C++
!  (xnl4v5_quad.cpp, structure XnlQuadPointers in xnl4v5_quad.h)
!
type, bind(c) :: xnl_quad_pointers
  integer(c_int) :: mkq, maq, klocus
  type(c_ptr) :: nloc, ik2, ia2, ik4, ia4, w1k2, w2k2, w3k2, w4k2, w1k4,    &
&   w2k4, w3k4, w4k4, zz
end type xnl_quad_pointers
!
interface
  integer(c_int) function xnl_quad_allocate_cpp(nkq, naq, iq_geom, klocus, &
&   pointers) bind(c, name="xnl_quad_allocate_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_quad_pointers
    integer(c_int), value, intent(in) :: nkq, naq, iq_geom, klocus
    type(xnl_quad_pointers), intent(out) :: pointers
  end function xnl_quad_allocate_cpp
end interface
!
!  Status report of the Xnl library (xnl4v5_report.cpp, declared in
!  xnl4v5_report.h). Q_ERROR adds the messages (warnings and errors), Q_REPORT
!  the output lines. The host model reads the messages with XNL_MESSAGE_COUNT,
!  XNL_MESSAGE_GET and XNL_MESSAGE_LINE, the output lines with
!  XNL_OUTPUT_COUNT and XNL_OUTPUT_GET, and clears the report with
!  XNL_REPORT_CLEAR
!
interface
  subroutine xnl_message_add_cpp(severity, name, name_length, text,         &
&   text_length, trace, trace_length) bind(c, name="xnl_message_add_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: severity, name_length, text_length, &
&     trace_length
    character(kind=c_char), intent(in) :: name(*), text(*), trace(*)
  end subroutine xnl_message_add_cpp
  subroutine xnl_message_line_cpp(line, line_length)                        &
&   bind(c, name="xnl_message_line_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: line_length
    character(kind=c_char), intent(in) :: line(*)
  end subroutine xnl_message_line_cpp
  integer(c_int) function xnl_message_count_cpp()                           &
&   bind(c, name="xnl_message_count_cpp")
    use, intrinsic :: iso_c_binding
  end function xnl_message_count_cpp
  integer(c_int) function xnl_message_get_cpp(index, severity, name,        &
&   name_length, text, text_length, trace, trace_length)                    &
&   bind(c, name="xnl_message_get_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: index, name_length, text_length,   &
&     trace_length
    integer(c_int), intent(out) :: severity
    character(kind=c_char), intent(out) :: name(*), text(*), trace(*)
  end function xnl_message_get_cpp
  subroutine xnl_message_line_get_cpp(index, line_index, line, line_length) &
&   bind(c, name="xnl_message_line_get_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: index, line_index, line_length
    character(kind=c_char), intent(out) :: line(*)
  end subroutine xnl_message_line_get_cpp
  subroutine xnl_output_add_cpp(channel, line, line_length)                 &
&   bind(c, name="xnl_output_add_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: channel, line_length
    character(kind=c_char), intent(in) :: line(*)
  end subroutine xnl_output_add_cpp
  integer(c_int) function xnl_output_count_cpp()                            &
&   bind(c, name="xnl_output_count_cpp")
    use, intrinsic :: iso_c_binding
  end function xnl_output_count_cpp
  integer(c_int) function xnl_output_get_cpp(index, line, line_length)      &
&   bind(c, name="xnl_output_get_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: index, line_length
    character(kind=c_char), intent(out) :: line(*)
  end function xnl_output_get_cpp
  subroutine xnl_report_clear_cpp() bind(c, name="xnl_report_clear_cpp")
    use, intrinsic :: iso_c_binding
  end subroutine xnl_report_clear_cpp
end interface
!
!  Input and scalar results of the C++ setup of the spectral grid
!  (xnl4v5_init.cpp, structures XnlInitSettings and XnlInitResult in
!  xnl4v5_init.h), used in Q_INIT
!
type, bind(c) :: xnl_init_settings
  integer(c_int) :: nkq, naq, iq_grid
  real(c_float) :: qf_tail, fqmin, fqmax, q_depth, q_grav, q_dird1, q_dird2, &
&   pi, dera, q_delta_in
end type xnl_init_settings
!
type, bind(c) :: xnl_init_result
  integer(c_int) :: iaref, iaq1, iaq2, iag1, iag2, iamax, ncirc
  real(c_float) :: qk_tail, eps_q, sk_max, wk_max, q_ffac, kqmin, kqmax,     &
&   q_kfac, q_sector, q_deltad, q_ang1, q_ang2, q_delta
end type xnl_init_result
!
interface
  subroutine q_init_cpp(settings, q_f, q_sig, q_k, q_kpow, q_cg, q_sk, q_df, &
&   q_dsig, q_dk, q_ad, q_a, result) bind(c, name="q_init_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_init_settings, xnl_init_result
    type(xnl_init_settings), intent(in) :: settings
    real(c_float), intent(out) :: q_f(*), q_sig(*), q_k(*), q_kpow(*),       &
&     q_cg(*), q_sk(*), q_df(*), q_dsig(*), q_dk(*), q_ad(*), q_a(*)
    type(xnl_init_result), intent(out) :: result
  end subroutine q_init_cpp
end interface
!
!  Settings of the Xnl library and messages of their check, for the C++
!  configuration (xnl4v5_config.cpp, structures XnlConfig and
!  XnlConfigMessage in xnl4v5_config.h)
!
type, bind(c) :: xnl_config
  integer(c_int) :: nlocus0, id_facmax, iq_filt, iq_gauleg, iq_locus,       &
&   iq_lump, iq_make, iq_mod, iq_compact, iq_search, iq_sym, iq_geom,       &
&   iq_dscale, iq_disp, iq_cple, iq_grid, iq_log, iq_prt, iq_screen,        &
&   iq_test, iq_trace, nkq, naq, klocus
  real(c_float) :: qf_krat, qf_dmax, qf_frac, q_sector, q_depth, q_dstep,   &
&   fqmin, fqmax, qf_tail
end type xnl_config
!
type, bind(c) :: xnl_config_message
  character(kind=c_char) :: name(16)    ! name of the error (Q_ERROR)
  character(kind=c_char) :: text(64)    ! message (Q_ERROR)
  character(kind=c_char) :: extra(64)   ! label or text of the extra line
  integer(c_int) :: extra_kind          ! 0 none, 1 label and values, 2 text
  integer(c_int) :: num_values          ! number of values of the extra line
  integer(c_int) :: values(2)           ! values of the extra line
end type xnl_config_message
!
interface
  integer(c_int) function xnl_default_settings_cpp(iquad, config)          &
&   bind(c, name="xnl_default_settings_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_config
    integer(c_int), value, intent(in) :: iquad
    type(xnl_config), intent(inout) :: config
  end function xnl_default_settings_cpp
  integer(c_int) function xnl_config_entry_cpp(key, key_length, value,     &
&   config) bind(c, name="xnl_config_entry_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_config
    character(kind=c_char), intent(in) :: key(*)
    integer(c_int), value, intent(in) :: key_length
    real(c_float), value, intent(in) :: value
    type(xnl_config), intent(inout) :: config
  end function xnl_config_entry_cpp
  integer(c_int) function xnl_check_config_cpp(config, messages,           &
&   max_messages) bind(c, name="xnl_check_config_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_config, xnl_config_message
    type(xnl_config), intent(in) :: config
    type(xnl_config_message), intent(out) :: messages(*)
    integer(c_int), value, intent(in) :: max_messages
  end function xnl_check_config_cpp
  integer(c_int) function xnl_klocus_cpp(config) bind(c, name="xnl_klocus_cpp")
    use, intrinsic :: iso_c_binding
    import :: xnl_config
    type(xnl_config), intent(in) :: config
  end function xnl_klocus_cpp
end interface
!
!  C++ translations of Q_DSCALE and Q_CHKCONS (xnl4v5_main.cpp, declared in
!  xnl4v5_main.h), called from the Fortran routines with the same names
!
interface
  real(c_float) function q_dscale_cpp(n, sigma, angle, nsig, nang, depth,  &
&   grav) bind(c, name="q_dscale_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: nsig, nang
    real(c_float), value, intent(in) :: depth, grav
    real(c_float), intent(in) :: n(nsig,nang), sigma(nsig), angle(nang)
  end function q_dscale_cpp
  subroutine q_chkcons_cpp(xnl, nk, ndir, nkq, naq, q_delta, q_dk, q_k,    &
&   q_sig, q_a, sum_e, sum_a, sum_mx, sum_my) bind(c, name="q_chkcons_cpp")
    use, intrinsic :: iso_c_binding
    integer(c_int), value, intent(in) :: nk, ndir, nkq, naq
    real(c_float), value, intent(in) :: q_delta
    real(c_float), intent(in) :: xnl(nk,ndir), q_dk(nkq), q_k(nkq),       &
&     q_sig(nkq), q_a(naq)
    real(c_float), intent(out) :: sum_e, sum_a, sum_mx, sum_my
  end subroutine q_chkcons_cpp
end interface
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
!------------------------------------------------------------------------------
!>
!> @brief Copy the settings of the module to the C++ settings (XNL_CONFIG).
!>
!> @param[out] config Settings.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 01-Dec-2026
!>
subroutine xnl_config_get(config)
implicit none
type(xnl_config), intent(out) :: config
config%nlocus0 = nlocus0;       config%id_facmax = id_facmax
config%iq_filt = iq_filt;       config%iq_gauleg = iq_gauleg
config%iq_locus = iq_locus;     config%iq_lump = iq_lump
config%iq_make = iq_make;       config%iq_mod = iq_mod
config%iq_compact = iq_compact; config%iq_search = iq_search
config%iq_sym = iq_sym;         config%iq_geom = iq_geom
config%iq_dscale = iq_dscale;   config%iq_disp = iq_disp
config%iq_cple = iq_cple;       config%iq_grid = iq_grid
config%iq_log = iq_log;         config%iq_prt = iq_prt
config%iq_screen = iq_screen;   config%iq_test = iq_test
config%iq_trace = iq_trace;     config%nkq = nkq
config%naq = naq;               config%klocus = klocus
config%qf_krat = qf_krat;       config%qf_dmax = qf_dmax
config%qf_frac = qf_frac;       config%q_sector = q_sector
config%q_depth = q_depth;       config%q_dstep = q_dstep
config%fqmin = fqmin;           config%fqmax = fqmax
config%qf_tail = qf_tail
end subroutine xnl_config_get
!------------------------------------------------------------------------------
!>
!> @brief Copy the C++ settings (XNL_CONFIG) to the settings of the module.
!>
!> @param[in] config Settings.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 01-Dec-2026
!>
subroutine xnl_config_put(config)
implicit none
type(xnl_config), intent(in) :: config
nlocus0 = config%nlocus0;       id_facmax = config%id_facmax
iq_filt = config%iq_filt;       iq_gauleg = config%iq_gauleg
iq_locus = config%iq_locus;     iq_lump = config%iq_lump
iq_make = config%iq_make;       iq_mod = config%iq_mod
iq_compact = config%iq_compact; iq_search = config%iq_search
iq_sym = config%iq_sym;         iq_geom = config%iq_geom
iq_dscale = config%iq_dscale;   iq_disp = config%iq_disp
iq_cple = config%iq_cple;       iq_grid = config%iq_grid
iq_log = config%iq_log;         iq_prt = config%iq_prt
iq_screen = config%iq_screen;   iq_test = config%iq_test
iq_trace = config%iq_trace;     nkq = config%nkq
naq = config%naq;               klocus = config%klocus
qf_krat = config%qf_krat;       qf_dmax = config%qf_dmax
qf_frac = config%qf_frac;       q_sector = config%q_sector
q_depth = config%q_depth;       q_dstep = config%q_dstep
fqmin = config%fqmin;           fqmax = config%fqmax
qf_tail = config%qf_tail
end subroutine xnl_config_put
!------------------------------------------------------------------------------
!>
!> @brief Convert a blank-padded C character array to a Fortran string.
!>
!> @param[in] chars Characters.
!> @returns Fortran string of the same length.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 01-Dec-2026
!>
function xnl_chars(chars) result(text)
implicit none
character(kind=c_char), intent(in) :: chars(:)
character(len=size(chars)) :: text
integer :: i
do i = 1, size(chars)
  text(i:i) = chars(i)
end do
end function xnl_chars
!------------------------------------------------------------------------------
!>
!> @brief Number of messages (warnings and errors) in the message log.
!>
!> @returns Number of messages.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 01-Dec-2026
!>
integer function xnl_message_count()
implicit none
xnl_message_count = xnl_message_count_cpp()
end function xnl_message_count
!------------------------------------------------------------------------------
!>
!> @brief Get a message of the message log.
!>
!> @param[in]  index    Index of the message (1 to XNL_MESSAGE_COUNT()).
!> @param[out] severity 1 warning, 2 error.
!> @param[out] name     Name of the error.
!> @param[out] text     Message.
!> @param[out] trace    Trace of the Xnl routines.
!> @param[out] nlines   Number of additional lines (XNL_MESSAGE_LINE).
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 01-Dec-2026
!>
subroutine xnl_message_get(index, severity, name, text, trace, nlines)
implicit none
integer, intent(in) :: index
integer, intent(out) :: severity, nlines
character(len=*), intent(out) :: name, text, trace
nlines = xnl_message_get_cpp(index, severity, name, len(name), text,       &
&  len(text), trace, len(trace))
end subroutine xnl_message_get
!------------------------------------------------------------------------------
!>
!> @brief Get an additional line of a message of the message log.
!>
!> @param[in]  index      Index of the message.
!> @param[in]  line_index Index of the line (1 to NLINES of XNL_MESSAGE_GET).
!> @param[out] line       The line.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 01-Dec-2026
!>
subroutine xnl_message_line(index, line_index, line)
implicit none
integer, intent(in) :: index, line_index
character(len=*), intent(out) :: line
call xnl_message_line_get_cpp(index, line_index, line, len(line))
end subroutine xnl_message_line
!------------------------------------------------------------------------------
!>
!> @brief Number of output lines in the status report.
!>
!> @returns Number of output lines.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 02-Dec-2026
!>
integer function xnl_output_count()
implicit none
xnl_output_count = xnl_output_count_cpp()
end function xnl_output_count
!------------------------------------------------------------------------------
!>
!> @brief Get an output line of the status report.
!>
!> @param[in]  index   Index of the line (1 to XNL_OUTPUT_COUNT()).
!> @param[out] channel Channel: XNL_OUT_LOG, XNL_OUT_PRT, XNL_OUT_TST or
!>                     XNL_OUT_SCR (the former files xnl4v5.log, xnl4v5.prt,
!>                     xnl4v5.tst and the screen).
!> @param[out] line    The line.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 02-Dec-2026
!>
subroutine xnl_output_get(index, channel, line)
implicit none
integer, intent(in) :: index
integer, intent(out) :: channel
character(len=*), intent(out) :: line
channel = xnl_output_get_cpp(index, line, len(line))
end subroutine xnl_output_get
!------------------------------------------------------------------------------
!>
!> @brief Remove all messages and output lines from the status report.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 02-Dec-2026
!>
subroutine xnl_report_clear()
implicit none
call xnl_report_clear_cpp()
end subroutine xnl_report_clear
subroutine xnl_grid_header_get(header, depth)
!------------------------------------------------------------------------------
!>
!> @brief Settings that determine the interaction grid, for the grid files.
!>
!> @param[out] header Settings (XNL_GRID_HEADER).
!> @param[in]  depth  Depth of the grid (S_DEPTH of Q_CTRGRID).
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 02-Dec-2026
!>
implicit none
type(xnl_grid_header), intent(out) :: header
real, intent(in) :: depth
header%nkq        = nkq
header%naq        = naq
header%nlocus0    = nlocus0
header%klocus     = size(quad_zz,3)
header%mkq        = size(quad_nloc,1)
header%maq        = size(quad_nloc,2)
header%iq_grid    = iq_grid
header%iq_geom    = iq_geom
header%iq_disp    = iq_disp
header%iq_cple    = iq_cple
header%iq_locus   = iq_locus
header%iq_lump    = iq_lump
header%iq_gauleg  = iq_gauleg
header%iq_mod     = iq_mod
header%iq_compact = iq_compact
header%iq_sym     = iq_sym
header%depth      = depth
header%q_grav     = q_grav
header%qk_tail    = qk_tail
end subroutine xnl_grid_header_get
!------------------------------------------------------------------------------
!>
!> @brief Add an additional line to the last message of the status report.
!>
!> @param[in] line The line.
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 01-Dec-2026
!>
subroutine q_message_line(line)
implicit none
character(len=*), intent(in) :: line
call xnl_message_line_cpp(line, len_trim(line))
end subroutine q_message_line
!------------------------------------------------------------------------------
!>
!> @brief Add the lines of the buffer Q_OUT to the status report.
!>
!> @details Replaces the output to the files and the screen: each former
!>  WRITE(unit,fmt) is a WRITE(Q_OUT,fmt) with the same format, followed by
!>  a call of Q_REPORT with the channel of the former unit. The lines written
!>  (one per record) are added to the report, without trailing blanks, and
!>  reset to ACHAR(0) for the next write.
!>
!> @param[in] channel Channel (XNL_OUT_LOG, XNL_OUT_PRT, XNL_OUT_TST or
!>                    XNL_OUT_SCR).
!>
!> @author Hendrik L. Tolman, Aldgisl (AI persona) @date 02-Dec-2026
!>
subroutine q_report(channel)
implicit none
integer, intent(in) :: channel
integer :: i
do i = 1, mq_out
  if(q_out(i)(1:1) == achar(0)) exit
  call xnl_output_add_cpp(channel, q_out(i), len_trim(q_out(i)))
  q_out(i) = achar(0)
end do
end subroutine q_report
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
!     02/12/2026   No files opened, output added to the status report
!                  (Q_REPORT); lines with unit numbers removed
!
!  1. Purpose:
!
!     Initialize coefficients, integration space, file i/o for computation
!     nonlinear quadruplet wave-wave interaction
!
!  2. Method
!
!     Set version number
!     Set unit number of the configuration file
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
!     4       Error in deleting *.ERR file (not used since 02/12/2026,
!             no error file)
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
integer idepth    !< index over water depths
integer igrid     !< status of quadruplet grid file
integer ia,ik     !< counters
!
real depmin       !< minimum water depth
real dstep        !< directional step
real dgap         !< directional gap between first and last direction
type(xnl_config) :: config  !< settings for the C++ computation of KLOCUS
character(len=80) line      !< additional line of a message
!
call q_setversion ! set version number
!------------------------------------------------------------------------------
! user defined settings
!------------------------------------------------------------------------------
q_mindepth = 0.1               ! Set minimum water depth
q_maxdepth = 2000              ! Set maximum water depth
q_dstep    = 0.1               ! Set minimum step for coding depth files
iufind     = 1                 ! search for unit numbers automatically
!----------------------------------------------------------------------------
! Initialisations
!
ierr     = 0                 ! set error condition
iq_stack   = 0                 ! initialize stack for tracing subroutines
qbase      = 'xnl4v5'          ! Base name for the configuration file
lastquadfile = 'quad?????_bqf.nc' ! Initialize name of last retrieved quad file
!
!  set values of physical quantities
!  and store them in quad data area
!
q_grav    = x_grav        ! gravitational acceleration
qf_tail   = pftail        ! Power of parametric spectral tail
iq_type   = iquad         ! Type of method to compute transfer
iq_prt    = 0             ! Print output on (print lines of the report)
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
! assign unit number of the configuration file
!
! If IUFIND=0, fixed prespecified unit numbers must be given
!    IUFIND=1, the numbers are searched automatically
!
! the library writes no files: the error, log, print and test files and the
! screen output are replaced by the status report (Q_REPORT, Q_ERROR)
!
if(iufind==0) then
  luq_cfg = 108
end if
!
write(q_out,'(a)') '---------------------------------------------------------------'
call q_report(xnl_out_prt)
write(q_out,'(a)') trim(q_version)
call q_report(xnl_out_prt)
write(q_out,'(a)') 'Solution of Boltzmann integral using Webb/Resio/Tracy method'
call q_report(xnl_out_prt)
write(q_out,'(a)') '---------------------------------------------------------------'
call q_report(xnl_out_prt)
write(q_out,*)
call q_report(xnl_out_prt)
write(q_out,'(a)') 'Initialisation'
call q_report(xnl_out_prt)
write(q_out,*)
call q_report(xnl_out_prt)
!
if(iproc >=0) then
  write(q_out,'(a,i5)') '(MPI) processor number:',iproc
  call q_report(xnl_out_prt)
end if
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
call xnl_config_get(config)
klocus = xnl_klocus_cpp(config)    ! C++, xnl4v5_config.cpp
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
    write(line,'(a,e12.5,f10.2)') 'Incorrect depth & minimum:',q_depth,q_mindepth
    call q_message_line(line)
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
    write(q_out,'(a)') 'XNL_INIT: For deep water only one grid suffices'
    call q_report(xnl_out_prt)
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
!     01/12/2026 DIAG set to zero for a depth below Q_MINDEPTH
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
!     For a depth below Q_MINDEPTH, XNL and DIAG are set to zero and a
!     warning is given (DIAG was undefined before 01/12/2026). Possible bug
!     (kept, not tested): IERR = 1 is overwritten at the end by IERR =
!     IQ_ERR, which a warning does not increment, so that IERR = 0 is
!     returned. The warning is reported to the host model through the
!     message log.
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
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4,f16.3,i4)') 'XNL_MAIN: Input arguments: iquad depth iproc:',&
&  iquad,depth,iproc
  call q_report(xnl_out_prt)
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
  diag = 0.          ! 01/12/2026: DIAG set to zero, was undefined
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
        if(iq_prt >=1) then
          write(q_out,'(a,f7.4)') 'XNL_MAIN depth scale factor:',q_dfac
          call q_report(xnl_out_prt)
        end if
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
    write(q_out,'(a)')        'XNL_MAIN: Conservation checks'
    call q_report(xnl_out_prt)
    write(q_out,'(a,4e13.5)') 'XNL_MAIN: E/A/MOMX/MOMY:',sum_e,sum_a,sum_mx,sum_my
    call q_report(xnl_out_prt)
  end if
end if
!
ierr = iq_err
!
if(iq_log >= 1) then
  write(q_out,*)
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'XNL_MAIN: Number of warnings:',iq_warn
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'XNL_MAIN: Number of errors  :',iq_err
  call q_report(xnl_out_log)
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
!     02/12/2026  QUAD arrays owned by C++ (xnl4v5_quad.cpp), accessed through
!                 pointers; dimensions MKQ and MAQ computed in C++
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
type(xnl_quad_pointers) :: qp  !< dimensions of and pointers to the QUAD arrays
!-------------------------------------------------------------------------------
call q_stack('+q_allocate')
!
mlocus = 1.3*nlocus0
!
!
if (allocated (q_sk)) deallocate (q_sk)  ; allocate(q_sk(0:nkq))
!
!  QUAD arrays and their dimensions MKQ and MAQ, owned by C++
!  (xnl4v5_quad.cpp), initialized there (QUAD_NLOC = -1, other values zero)
!
if(xnl_quad_allocate_cpp(nkq, naq, iq_geom, klocus, qp) /= 0) then
  call q_error('e','MEMORY','Q_ALLOCATE: allocation of QUAD arrays failed')
  call q_stack('-q_allocate')
  return
end if
mkq = qp%mkq
maq = qp%maq
call c_f_pointer(qp%nloc, quad_nloc, (/ mkq, maq /))
call c_f_pointer(qp%ik2,  quad_ik2,  (/ mkq, maq, klocus /))
call c_f_pointer(qp%ia2,  quad_ia2,  (/ mkq, maq, klocus /))
call c_f_pointer(qp%ik4,  quad_ik4,  (/ mkq, maq, klocus /))
call c_f_pointer(qp%ia4,  quad_ia4,  (/ mkq, maq, klocus /))
call c_f_pointer(qp%w1k2, quad_w1k2, (/ mkq, maq, klocus /))
call c_f_pointer(qp%w2k2, quad_w2k2, (/ mkq, maq, klocus /))
call c_f_pointer(qp%w3k2, quad_w3k2, (/ mkq, maq, klocus /))
call c_f_pointer(qp%w4k2, quad_w4k2, (/ mkq, maq, klocus /))
call c_f_pointer(qp%w1k4, quad_w1k4, (/ mkq, maq, klocus /))
call c_f_pointer(qp%w2k4, quad_w2k4, (/ mkq, maq, klocus /))
call c_f_pointer(qp%w3k4, quad_w3k4, (/ mkq, maq, klocus /))
call c_f_pointer(qp%w4k4, quad_w4k4, (/ mkq, maq, klocus /))
call c_f_pointer(qp%zz,   quad_zz,   (/ mkq, maq, klocus /))
!
if(iq_log >=1) then
  write(q_out,'(a,4i4)') &
&  'Q_ALLOCATE:  mkq maq mlocus klocus:',mkq,maq,mlocus,klocus
  call q_report(xnl_out_log)
end if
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
  write(q_out,'(a)')    'Q_ALLOCATE: size of arrays'
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'Q_ALLOCATE: mkq  :',mkq
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'Q_ALLOCATE: maq  :',maq
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'Q_ALLOCATE: nkq  :',nkq
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'Q_ALLOCATE: naq  :',naq
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'Q_ALLOCATE: mlocus:',mlocus
  call q_report(xnl_out_log)
  write(q_out,'(a,i4)') 'Q_ALLOCATE: klocus:',klocus
  call q_report(xnl_out_log)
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
!     01/12/2026  Checks moved to C++ (XNL_CHECK_CONFIG_CPP, xnl4v5_config.cpp);
!                 checks of IQ_INTERP, IQ_INTEG and IQ_TRF removed with these
!                 settings; this fixes the check of IQ_INTEG, which tested
!                 IQ_MAKE > 3. Possible bugs kept: see xnl4v5_config.h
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
type(xnl_config) :: config                 ! settings
type(xnl_config_message) :: messages(40)   ! errors found
integer nmsg, imsg                         ! number of errors, counter
character(len=80) line                     ! additional line of a message
!
call q_stack('+Q_CHKCONFIG')
!
!  check in C++ (xnl4v5_config.cpp), report errors as before
!
call xnl_config_get(config)
nmsg = xnl_check_config_cpp(config, messages, size(messages))
if(nmsg < 0) call q_error('e','MEMORY','Q_CHKCONFIG: allocation failed')
do imsg = 1, nmsg
  call q_error('e',trim(xnl_chars(messages(imsg)%name)),trim(xnl_chars(messages(imsg)%text)))
  select case(messages(imsg)%extra_kind)
  case(1)
    write(line,'(1x,a,2i4)') trim(xnl_chars(messages(imsg)%extra)), &
&     messages(imsg)%values(1:messages(imsg)%num_values)
    call q_message_line(line)
  case(2)
    call q_message_line(xnl_chars(messages(imsg)%extra))
  end select
end do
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
!     01/12/2026 Computation moved to C++ (Q_CHKCONS_CPP, xnl4v5_main.cpp)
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
!     Q_CHKCONS_CPP (C++, xnl4v5_main.cpp, declared in xnl4v5_main.h)
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!
!  possible bug (kept): the stack name is Q_CHKLAW instead of Q_CHKCONS
!
call q_stack('+q_chklaw')
!
!  integrals in C++. Possible bug (kept): the loops run over NKQ and NAQ,
!  not over NK and NDIR (equal in the Xnl library)
!
call q_chkcons_cpp(xnl, nk, ndir, nkq, naq, q_delta, q_dk, q_k, q_sig, q_a, &
&  sum_e, sum_a, sum_mx, sum_my)
!
call q_stack('-q_chklaw')
!
return
end subroutine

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
!     01/12/2026  Possible bugs in the check of an existing BQF file documented
!                 (see Remarks), including the crash after a READBQF warning
!     02/12/2026  Grid files in NetCDF-4 (quadNNNNN_bqf.nc), checked and read
!                 in C++ (xnl4v5_io.cpp) with a check of all grid settings;
!                 the possible bugs of 01/12/2026 are fixed (see Remarks)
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
!     XNL_GRID_HEADER_GET
!     xnl_grid_file_check_cpp (C++, xnl4v5_io.cpp)
!     xnl_grid_file_read_cpp  (C++, xnl4v5_io.cpp)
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
!     Since 02/12/2026 the grid file is a NetCDF-4 file quadNNNNN_bqf.nc,
!     written by Q_MAKEGRID and checked and read in C++ (xnl4v5_io.cpp).
!     Old (unformatted) BQF files are not read and not removed. The status
!     of the file (ISTAT) is 0 valid, 1 missing, 2 settings differ,
!     3 unreadable, 4 NetCDF not available. With status 3 a READBQF
!     warning is given and the grid is generated again; with status 4 a
!     NONETCDF warning is given and the grid is generated in memory only.
!
!     Possible bugs of the check of the old BQF file, documented 01/12/2026,
!     fixed 02/12/2026 by the NetCDF grid file (the fixes do not change the
!     results for a valid file):
!     - The header (Q_HEADER) contained NAQ, NKQ, NLOCUS0, IQ_GRID, IQ_GEOM,
!       IQ_DISP, IQ_CPLE, IQ_LOCUS and IQ_INTERP only, so that a file made
!       with other values of IQ_LUMP, IQ_GAULEG, IQ_MOD, IQ_COMPACT, IQ_SYM,
!       QK_TAIL or Q_GRAV was reused. Fixed: all settings that change the
!       grid are stored as attributes and checked (integers exactly,
!       Q_GRAV and QK_TAIL bitwise).
!     - The QUAD arrays were read without a check of IOSTAT, so that a read
!       error stopped the program, and a too large record was read only in
!       part. Fixed: all NetCDF calls and the sizes of the variables are
!       checked; an error gives status 3.
!     - The radian frequencies were compared with an absolute tolerance of
!       0.01 rad/s. Fixed: relative tolerance of 1.E-5; the directions are
!       compared within 0.01 degrees and the depth (IQ_DISP>1) within 0.09 m.
!     - After a READBQF warning the file was deleted with Z_FILEIO, which
!       set LUQ_BQF to -1, and then closed again with CLOSE(LUQ_BQF), which
!       crashed the program (segmentation fault with gfortran). Fixed: no
!       Fortran units are used; an unreadable file is replaced by a new
!       file (written to a temporary file and renamed).
!     - Q_MAKEGRID wrote IQ_GEOM, IQ_DISP, IQ_GEOM, while the third value
!       was read as IZ_CPLE. Fixed: IQ_CPLE is stored as an attribute.
!
!  8. Structure
!
!     Make header of grid file (settings of the grid)
!     Construct name of grid file
!     Check grid file in C++ (existence, settings, directions,
!       radian frequencies, depth)
!     set status of grid file
!
!     set status of generating/reading grid file
!
!     if make new grid
!       compute grid parameters
!       write grid file (C++)
!     else
!       read grid parameters from file (C++)
!     end if
!
!
!  9. Switches
!
! 10. Source code
!-------------------------------------------------------------------------------
!     Local variables
!
integer istat                          ! status of the grid file (C++)
type(xnl_grid_header) :: header        ! settings of the grid (C++)
character(len=160) reason              ! explanation of the status
character(len=80) line                 ! additional line of a message
integer idep,jdep                      ! coded depth
real s_depth                           ! depth of the grid
real q_depth_saved                     ! save input water depth, needed after call to Q_MAKEGRID
!------------------------------------------------------------------------------
!
call q_stack('+q_ctrgrid')
!
!  echo input arguments
!
!
q_depth_saved = q_depth
!
if(iq_prt>=2) then
  write(q_out,'(a,3i5)') 'Q_CTRGRID: naq nkq nlocus0:',naq,nkq,nlocus0
  call q_report(xnl_out_prt)
  write(q_out,'(a,3i3)') 'Q_CTRGRID: iq_grid,iq_geom,iq_disp:',iq_grid,iq_geom,iq_disp
  call q_report(xnl_out_prt)
  write(q_out,'(a,3i3)') 'Q_CTRGRID: iq_cple,iq_locus,iq_interp:',iq_cple,iq_locus,1
  call q_report(xnl_out_prt)
end if
!
!------------------------------------------------------------------------------
! construct name of grid file
!
if(iq_disp==1) then
  bqname = 'quad99999_bqf.nc'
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
  bqname = 'quad00000_bqf.nc'
  write(bqname(5:9),'(i5.5)') min(int(q_maxdepth*10),jdep)
!
else
  call q_error('e','DISPER','Incorrect value for IQ_DISP')
  write(line,'(a,i4)') 'IQ_DISP=',iq_disp
  call q_message_line(line)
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
  if(iq_screen>0) then
    write(q_out,'(2a)')   'Q_CTRGRID: Rereading of bqfile skipped: ',lastquadfile
    call q_report(xnl_out_scr)
  end if
  igrid = 0
  call q_stack('-q_ctrgrid')
  return
end if
!-------------------------------------------------------------------------------------------
if(iq_prt >= 2) then
  write(q_out,'(2a)') 'Q_CTRGRID: Name of grid file:',trim(bqname)
  call q_report(xnl_out_prt)
end if
!------------------------------------------------------------------------------
!
!  check the grid file in C++ (xnl4v5_io.cpp): all settings of the grid, the
!  spectral grid and the depth (replaces the header check of the BQF file)
!
call xnl_grid_header_get(header, s_depth)
istat = xnl_grid_file_check_cpp(bqname, len_trim(bqname), header, q_sig,  &
&  q_ad, reason, len(reason))
if(itask==2 .and. iq_make==2) istat = 1
!
select case(istat)
case(0)
  if(iq_prt >= 2) then
    write(q_out,'(2a)') 'Q_CTRGRID: Valid grid file detected: ',trim(bqname)
    call q_report(xnl_out_prt)
  end if
  lq_grid = .false.
  igrid   = 0
case(2)
  if(iq_prt >= 2) then
    write(q_out,'(2a)') 'Q_CTRGRID: Settings of grid file differ: ',trim(reason)
    call q_report(xnl_out_prt)
    write(q_out,'(a)')  'Q_CTRGRID: A new grid will be generated'
    call q_report(xnl_out_prt)
  end if
  lq_grid = .true.
  igrid   = 2
case(3)
  call q_error('w','READBQF','Read error in grid file '//trim(bqname))
  call q_message_line(trim(reason))
  call q_message_line('A new grid file will be generated')
  lq_grid = .true.
  igrid   = 3
case default
  lq_grid = .true.
  igrid   = 1
end select
!------------------------------------------------------------------------------
if(itask==1) then
  call q_stack('-q_ctrgrid')
  return
end if
!-----------------------------------------------------------------------------
!  read the grid file in C++ if it is valid; a read error after a successful
!  check leads to a new grid
!
if(.not. lq_grid .and. iq_make/=2 .and. iq_make/=3) then
  if(iq_screen >= 1) then
    write(q_out,'(2a)') 'Q_CTRGRID: Reading existing grid: ',trim(bqname)
    call q_report(xnl_out_scr)
  end if
  if(iq_prt >= 1) then
    write(q_out,'(2a)')  'Q_CTRGRID: Existing grid will be read:',trim(bqname)
    call q_report(xnl_out_prt)
  end if
  if(iq_log >= 1) then
    write(q_out,'(2a)')  'Q_CTRGRID: Existing grid will be read:',trim(bqname)
    call q_report(xnl_out_log)
  end if
!
  istat = xnl_grid_file_read_cpp(bqname, len_trim(bqname), header, q_sig, &
&   q_ad, reason, len(reason))
  if(istat == 0) then
    nlocus = nlocus0
    lastquadfile = bqname
  else
    call q_error('w','READBQF','Read error in grid file '//trim(bqname))
    call q_message_line(trim(reason))
    call q_message_line('A new grid file will be generated')
    lq_grid = .true.
  end if
end if
!-----------------------------------------------------------------------------
!  if lq_grid==true  a new grid has to be generated
!  or iq_make==2     always make an interaction grid
!  or iq_make==3     as 2, plus stop after making grid
!
if(lq_grid .or. iq_make==2 .or. iq_make==3) then
!
  if(iq_log >= 1) then
    write(q_out,*)
    call q_report(xnl_out_log)
    write(q_out,'(a)') 'Q_CTRGRID: New grid will be generated'
    call q_report(xnl_out_log)
    write(q_out,'(a,a)') 'Q_CTRGRID: Name of grid file:',trim(bqname)
    call q_report(xnl_out_log)
  end if
!
  if(iq_screen >= 1) then
    write(q_out,'(2a)') &
& 'Q_CTRGRID: Generating wave number grid for quadruplet interactions: ',trim(bqname)
    call q_report(xnl_out_scr)
  end if
!
  q_depth = s_depth
  call q_makegrid
  q_depth = q_depth_saved
!
  if(iq_err /=0) then
    lastquadfile = 'quad_err__bqf.nc'
    call q_stack('-q_ctrgrid')
    return
  end if
!
  igrid = 0
!
  if(iq_screen >=1) then
    write(q_out,'(a)') 'Q_CTRGRID: Grid generation completed succesfully'
    call q_report(xnl_out_scr)
  end if
end if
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
!> @param[in]   n       N(nsig,nang) Action density.
!> @param[in]   sigma   Sigma values.
!> @param[in]   angle   Directions in (radians).
!> @param[in]   nsig    Number of sigma-values.
!> @param[in]   nang    Number of directions.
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
!      01/12/2026  Computation moved to C++ (Q_DSCALE_CPP, xnl4v5_main.cpp)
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
!     Q_STACK
!     Q_DSCALE_CPP (C++, xnl4v5_main.cpp, declared in xnl4v5_main.h), with
!     Z_WNUMB and Z_STEPS in C++
!
!  7. Remarks
!
!     Possible bugs (kept, see xnl4v5_main.h): at least two directions are
!     needed; Z_STEPS leaves the steps undefined for two frequencies.
!     The documentation of the arguments above (doxygen block) was shifted
!     by one argument in the original code; the list in 3. is correct.
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!
call q_stack('+q_dscale')
!
q_dfac = q_dscale_cpp(n, sigma, angle, nsig, nang, depth, grav)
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
!           01/12/2026   Message added to the message log of the host model
!                        (xnl4v5_messages.cpp); STOP after more than 10
!                        warnings removed
!           02/12/2026   No error file (xnl4v5.err) and screen output: the
!                        message, with the trace, is only added to the
!                        status report (xnl4v5_report.cpp). The explanation
!                        of the error from the file xnl5_errors.txt removed
!                        (the file is not distributed with WW3)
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
!     The host model prints the messages of the status report (in WW3,
!     W3SNL2M of w3snl2md.F90), formerly written to the file xnl4v5.err
!
integer j_stack         ! counter in the stack
character(len=256) trace ! trace of routines for the status report
!
!  count the warnings and errors
!
if(index('wW',err_type) > 0) then
  iq_warn = iq_warn + 1
elseif(index('eE',err_type) > 0) then
  iq_err = iq_err + 1
end if
!
!  add the message to the status report for the host model, with the stack
!  of subroutines to trace the location where the error occurred
!
trace = ' '
do j_stack=1,iq_stack
  if(j_stack == 1) then
    trace = trim(cstack(j_stack))
  else
    trace = trim(trace)//' > '//trim(cstack(j_stack))
  end if
end do
if(index('wW',err_type) > 0) then
  call xnl_message_add_cpp(1, err_name, len_trim(err_name), err_msg,      &
&   len_trim(err_msg), trace, len_trim(trace))
else
  call xnl_message_add_cpp(2, err_name, len_trim(err_name), err_msg,      &
&   len_trim(err_msg), trace, len_trim(trace))
end if
!
!  the STOP after more than 10 warnings is removed (01/12/2026), the warnings
!  are reported to the host model through the status report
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
!     01/12/2026 Computation moved to C++ (Q_INIT_CPP, xnl4v5_init.cpp),
!                print output kept here; EPS_K, REL_K and Q_XK removed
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
!     Q_INIT_CPP (C++, xnl4v5_init.cpp, declared in xnl4v5_init.h), with
!     Z_CMPCG, Z_STEPS and Z_WNUMB in C++
!
!  7. Remarks
!
!     Possible bugs kept (see xnl4v5_init.h): for the full circle the first
!     direction is 0 degrees (direction offsets of WW3 are ignored), and
!     Q_ANG2 is computed from Q_DELTA in radians of the previous call; for
!     sector grids the directions of the host model are expected in degrees,
!     while WW3 passes radians; the step above the grid is SK_MAX = 50.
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
type(xnl_init_settings) :: settings  ! input of Q_INIT_CPP
type(xnl_init_result)   :: result    ! scalar results of Q_INIT_CPP
!
!------------------------------------------------------------------------------
!
call q_stack('+q_init')
!
!  compute spectral grid in C++
!
settings%nkq        = nkq
settings%naq        = naq
settings%iq_grid    = iq_grid
settings%qf_tail    = qf_tail
settings%fqmin      = fqmin
settings%fqmax      = fqmax
settings%q_depth    = q_depth
settings%q_grav     = q_grav
settings%q_dird1    = q_dird1
settings%q_dird2    = q_dird2
settings%pi         = pi
settings%dera       = dera
settings%q_delta_in = q_delta
!
call q_init_cpp(settings, q_f, q_sig, q_k, q_kpow, q_cg, q_sk, q_df, q_dsig, &
&  q_dk, q_ad, q_a, result)
!
qk_tail  = result%qk_tail
eps_q    = result%eps_q
sk_max   = result%sk_max
wk_max   = result%wk_max
q_ffac   = result%q_ffac
kqmin    = result%kqmin
kqmax    = result%kqmax
q_kfac   = result%q_kfac
iaref    = result%iaref
iaq1     = result%iaq1
iaq2     = result%iaq2
q_sector = result%q_sector
q_deltad = result%q_deltad
q_ang1   = result%q_ang1
q_ang2   = result%q_ang2
q_delta  = result%q_delta
ncirc    = result%ncirc
iag1     = result%iag1
iag2     = result%iag2
iamax    = result%iamax
!
!  print output, as before
!
if(iq_prt >=2) then
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a,f6.1)') 'Q_INIT:  E(f)_tail: ',qf_tail
  call q_report(xnl_out_prt)
  write(q_out,'(a,f6.1)') 'Q_INIT:  N(k)_tail: ',qk_tail
  call q_report(xnl_out_prt)
end if
!
if(iq_prt>=2) then
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a)') 'Basic wave numbers, frequencies'
  call q_report(xnl_out_prt)
  do ikq=1,nkq
    write(q_out,'(a,i4,3f10.5,e12.4)') 'Q_INIT: ikq f sigma k k^p:', &
&    ikq,q_f(ikq),q_sig(ikq),q_k(ikq),q_kpow(ikq)
    call q_report(xnl_out_prt)
  end do
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a)') 'Extended wave numbers and spacing'
  call q_report(xnl_out_prt)
end if
!
if(iq_prt >= 2) then
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a)') 'Q_INIT: Additional information'
  call q_report(xnl_out_prt)
  write(q_out,'(a,f8.1)')  'Q_depth (m):',q_depth
  call q_report(xnl_out_prt)
  write(q_out,'(a,i3)')    'Number of frequencies:',nkq
  call q_report(xnl_out_prt)
  write(q_out,'(a,f8.4)')  'Geometric f-spacing factor:',q_ffac
  call q_report(xnl_out_prt)
  write(q_out,'(a,f8.4)')  'Geometric k-spacing factor:',q_kfac
  call q_report(xnl_out_prt)
  write(q_out,'(a,2f8.3)') 'fmin fmax (Hz):',fqmin,fqmax
  call q_report(xnl_out_prt)
  write(q_out,'(a,2f8.3)') 'kmin kmax (Hz):',kqmin,kqmax
  call q_report(xnl_out_prt)
  write(q_out,*)
  call q_report(xnl_out_prt)
!
  write(q_out,*) '     i      f         df       sig      dsig       k         dk         cg'
  call q_report(xnl_out_prt)
!
  do ikq=1,nkq
    write(q_out,'(1x,i4,7f10.4)') &
 &  ikq,q_f(ikq),q_df(ikq),q_sig(ikq),q_dsig(ikq),q_k(ikq),q_dk(ikq),q_cg(ikq)
    call q_report(xnl_out_prt)
  end do
end if
!
if(iq_prt >= 2) then
  write(q_out,'(a,i4)') &
&  'Q_INIT: Index of first direction for reference:',iaref
  call q_report(xnl_out_prt)
end if
!
if(iq_prt >= 2) then
  write(q_out,'(a,2i4)') &
&  'Q_INIT: Range of indices for loop over directions:',iaq1,iaq2
  call q_report(xnl_out_prt)
end if
!
if(iq_grid==1 .or. iq_grid==2) then
  if(iq_prt>0) then
    write(q_out,'(a)') 'Q_INIT: take care of q_dird1 and check if sector is OK'
    call q_report(xnl_out_prt)
  end if
end if
!
if(iq_prt >= 2) then
  write(q_out,'(a,3f10.3)')     'Q_INIT: d(1),d(n),dsector:',q_dird1,q_dird2,q_sector
  call q_report(xnl_out_prt)
  write(q_out,'(a,f6.2,a)')     'Q_INIT: Angular step     :',q_deltad,' degrees'
  call q_report(xnl_out_prt)
  write(q_out,'(a,2f8.2,i4,a)') 'Q_INIT: ang1 ang2 nang   :',q_ang1,q_ang2,naq,' degrees'
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)')         'Q_INIT: #Angles on circle:',ncirc
  call q_report(xnl_out_prt)
  write(q_out,*)
  call q_report(xnl_out_prt)
!
  do iaq=1,naq
    write(q_out,'(a,i4,f10.4,f10.2)') 'Q_INIT: iaq q_a q_ad:',iaq,q_a(iaq),q_ad(iaq)
    call q_report(xnl_out_prt)
    if(iaq==naq) then
      write(q_out,*)
      call q_report(xnl_out_prt)
    end if
  end do
end if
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
!     02/12/2026  Grid file written in NetCDF-4 (quadNNNNN_bqf.nc) by C++
!                 (xnl4v5_io.cpp), replacing the BQF file; a write error is a
!                 warning (WRITEBQF), the grid in memory is used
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
!     Possible bug of the former Q_MODIFY, fixed 02/12/2026: for an
!     interpolation error, the messages of Z_INTP1 were written to LUQ_ERR
!     before Q_ERROR opened the error file. If the error file was not opened
!     before, this write failed or went to an unnamed file, depending on
!     IUFIND. The messages are now only additional lines of the message in
!     the status report (no error file).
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
logical lwrite   ! indicator if the interaction grid has been computed successfully
integer istat    ! status of writing the grid file (C++)
type(xnl_grid_header) :: header  ! settings of the grid, for the grid file
character(len=160) reason        ! explanation of a write error
logical failed   ! indicates if the calculation failed
!
type(xnl_grid_settings) :: settings   ! settings of Q_MAKEGRID_CPP
type(xnl_grid_status)   :: status     ! result of Q_MAKEGRID_CPP
!
character(len=80) line                ! additional line of a message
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
  call q_message_line('Q_CMPLOCUS: ratio > 1.5')
  call q_stack('-q_cmplocus')
case(4)
  call q_stack('+q_modify')
  ! possible bug (kept): the error is counted twice, here and in Q_ERROR,
  ! as in the former Q_MODIFY
  iq_err = iq_err + 1
  call q_error('e','INTER','Problem in interpolation process')
  do i=1,7
    if(status%intp(i) > 0) then
      write(line,*) 'Z_INTP1 '//trim(intp_name(i))//', ierr=',status%intp(i)
      call q_message_line(line)
    end if
  end do
  call q_stack('-q_modify')
case(6)
  call q_error('e','MEMORY','Number of points on locus larger than KLOCUS')
end select
!
if (.not. failed) then
  !------------------------------------------------------------------------------
  !  write the grid file (NetCDF-4) in C++ (xnl4v5_io.cpp); if it cannot be
  !  written, the grid in memory is used for this run
  !------------------------------------------------------------------------------
  !
  call xnl_grid_header_get(header, q_depth)
  istat = xnl_grid_file_write_cpp(bqname, len_trim(bqname), header, q_sig, &
&   q_ad, q_version, len_trim(q_version), reason, len(reason))
  if(istat == 4) then
    call q_error('w','NONETCDF','Grid file not written, built without NetCDF')
  elseif(istat /= 0) then
    call q_error('w','WRITEBQF','Grid file '//trim(bqname)//' could not be written')
    call q_message_line(trim(reason))
  end if
  !
  lwrite = .true.
  lastquadfile = bqname
  !
  if(iq_screen >= 1 .and. iq_test>=1) then
    write(q_out,'(2a)') 'q_makegrid: LASTQUADFILE: ',lastquadfile
    call q_report(xnl_out_scr)
  end if
end if
!
if(.not. lwrite) then
  if(iq_log > 0) then
    write(q_out,*)
    call q_report(xnl_out_log)
    write(q_out,*) 'Q_MAKEGRID: Grid file ',trim(bqname),' not written'
    call q_report(xnl_out_log)
    write(q_out,*) 'Q_MAKEGRID: Since an error occurred during the generation'
    call q_report(xnl_out_log)
    write(q_out,*) 'Q_MAKEGRID: of the interaction grid'
    call q_report(xnl_out_log)
  end if
end if
!-------------------------------------------------------------------------------
!  write statistics of compacting to print file
!
if(iq_prt >=1) then
  if(iq_compact==0) nztot1 = nztot2
  write(q_out,'(a,i10)') 'Total number of points on loci        :',nztot2
  call q_report(xnl_out_prt)
  write(q_out,'(a,i10)') 'Total number of stored points on locus:',nztot1
  call q_report(xnl_out_prt)
  write(q_out,'(a,i10)') 'Total number of zero points on locus  :',nztot2-nztot1
  call q_report(xnl_out_prt)
  write(q_out,'(a,f8.2)') 'Reduction factor (%):',real(nztot2-nztot1)/real(nztot2)*100.
  call q_report(xnl_out_prt)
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
!     01/12/2026  Defaults and processing of the keys moved to C++
!                 (xnl4v5_config.cpp); the file is still read here.
!                 Keys INTEG, INTERP, T13, TRANSF and XDIA removed (settings
!                 never used); they are now ignored as unknown keys.
!                 Possible bugs kept: see xnl4v5_config.h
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
type(xnl_config) :: config ! settings, for the C++ code
integer icpp               ! return code of the C++ code
character(len=80) line     ! additional line of a message
!--------------------------------------------------------------------------------
!
call q_stack('+q_setconfig')
!--------------------------------------------------------------------------------
! default settings and settings depending on IQUAD, in C++ (xnl4v5_config.cpp)
!--------------------------------------------------------------------------------
call xnl_config_get(config)
icpp = xnl_default_settings_cpp(iquad, config)
call xnl_config_put(config)
!
if(icpp /= 0) then
  if(iq_screen>0) then
    write(q_out,'(a,i4)') 'Q_SETCONFIG: iquad=',iquad
    call q_report(xnl_out_scr)
  end if
  call q_error('e','IQUAD','No valid value of iquad has been given, default settings')
  write(line,'(a,i4)') 'Q_SETCONFIG: Value of IQUAD:',iquad
  call q_message_line(line)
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
    write(q_out,*)
    call q_report(xnl_out_log)
    write(q_out,'(a)') 'Q_SETCONFIG: Configuration file '//trim(qbase)//'.cfg has been found'
    call q_report(xnl_out_log)
    write(q_out,'(a,i4)') 'Q_SETCONFIG: '//trim(qbase)//'.cfg connected to :',luq_cfg
    call q_report(xnl_out_log)
  end if
!
  iend = 0
!
  do while (iend==0)
    read(luq_cfg,*,iostat=iend) cpar,rpar
!
    call z_upper(cpar) ! Convert string to upper case
!
    if(iend==0) then   ! process the command in C++
      icpp = xnl_config_entry_cpp(cpar, len(cpar), rpar, config)
      if(icpp == 1) then
        if(config%iq_screen>0) then
          write(q_out,'(a)') 'Q_SETCONFIG: geometric scaling disabled'
          call q_report(xnl_out_scr)
        end if
        if(config%iq_prt>=1) then
          write(q_out,'(a)') 'Q_SETCONFIG: geometric scaling disabled'
          call q_report(xnl_out_prt)
        end if
      end if
    end if
  end do
!
  call xnl_config_put(config)
!
  close(luq_cfg)
!
  if(iq_log >= 1) then
    write(q_out,'(a,i4)') &
& 'Q_SETCONFIG: '//trim(qbase)//'.cfg disconnected from :',luq_cfg
    call q_report(xnl_out_log)
  end if
!
else
!  iq_prt = 1
  if(iq_log >= 1) then
    write(q_out,*)
    call q_report(xnl_out_log)
    write(q_out,'(a)') 'Q_SETCONFIG: Configuration file '//trim(qbase)//'.CFG has not been found'
    call q_report(xnl_out_log)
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
!     02/12/2026  Bug fixed: undefined depth and scale factor for the grid of
!                 the target depth (see Remarks)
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
!     Bug fixed (02/12/2026): if a grid exists for the requested depth
!     (first test), Q_DEPTH was "restored" with S_DEPTH before S_DEPTH was
!     set, so that the depth passed to the kernel was undefined (a value
!     left on the stack), and Q_SCALE kept the value of the previous call.
!     In tests with SEARCH = 1, the transfer was wrong or zero for these
!     depths, depending on the compiler and optimization. S_DEPTH is now set
!     first, and Q_SCALE = 1 for the grid of the target depth.
!     Because the original code used an undefined value, results with
!     SEARCH = 1 are not bitwise identical to those of the original Fortran
!     code for these depths (with the same fix applied to the original code,
!     they are). Results without SEARCH (the WW3 default; SEARCH = 1 can only
!     be set in xnl4v5.cfg) are not affected.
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
!  bug fixed (02/12/2026): save the target depth before the first test, it
!  is used below to restore Q_DEPTH (was undefined, see Remarks)
!
s_depth = depth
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
  if(iq_screen>=1) then
    write(q_out,'(a)') 'Q_SEARCHGRID: grid accepted, read whole database'
    call q_report(xnl_out_scr)
  end if
!
  call q_ctrgrid(2,igrid)
  !
  !  restore water depth (S_DEPTH is set above, bug fixed 02/12/2026), and
  !  no scaling for the grid of the target depth (bug fixed 02/12/2026,
  !  Q_SCALE kept the value of the previous call)
  q_depth = s_depth
  q_scale = 1.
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
if(iq_prt>=1) then
  write(q_out,*)
  call q_report(xnl_out_prt)
end if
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
  write(q_out,'(a,3f8.2)') 'Q_SEARCHGRID: d_lower d_target d_upper      :',d_lower,s_depth,d_upper
  call q_report(xnl_out_prt)
  write(q_out,'(a,2f8.2)') 'Q_SEARCHGRID: r_lower r_upper               :',r_lower,r_upper
  call q_report(xnl_out_prt)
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
  write(q_out,'(a,2f8.4)') 'Q_SEARCHGRID: target and nearest scale factors:',dfac1,dfac2
  call q_report(xnl_out_prt)
  write(q_out,'(a,f8.4)')  'Q_SEARCHGRID: compound scale factor           :',q_scale
  call q_report(xnl_out_prt)
end if
!
!  Read BQF for nearest valid water depth
!
call q_ctrgrid(2,igrid)
if(iq_prt>=2) then
  write(q_out,'(a,f12.2)') 'Q_SEARCHGRID: Q_CTRGRID called with depth:',q_depth
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)') 'Q_SEARCHGRID: igrid of nearest grid operation:',igrid
  call q_report(xnl_out_prt)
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
!     02/12/2026  Trace added to the status report (Q_REPORT); the module
!                 name of a STACKNAME error only as additional line of the
!                 message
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
  if(iq_prt>0) then
    write(q_out,'(2a)') 'TRACE -> ',trim(mod_name)
    call q_report(xnl_out_prt)
  end if
  if(iq_test>0) then
    write(q_out,'(2a)') 'TRACE -> ',trim(mod_name)
    call q_report(xnl_out_tst)
  end if
  if(iq_screen >= 2) then
    write(q_out,'(2a)') 'TRACE -> ',trim(mod_name)
    call q_report(xnl_out_scr)
  end if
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
    call q_error('e','STACKNAME',' ')
    call q_message_line('Module name: '//trim(mod_name))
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
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a)') 'Summary of settings for QUAD computation'
  call q_report(xnl_out_prt)
  write(q_out,'(a)') '------------------------------------------------'
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)')     'Number of wave numbers          :',nkq
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)')     'Number of directions            :',naq
  call q_report(xnl_out_prt)
  write(q_out,'(a,f10.5)')  'Minimum frequency (Hz)          :',fqmin
  call q_report(xnl_out_prt)
  write(q_out,'(a,f10.5)')  'Maximum frequency (Hz)          :',fqmax
  call q_report(xnl_out_prt)
  write(q_out,'(a,f10.2)')  'Water depth (m)                 :',q_depth
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)')     'Preferred number of locus points:',nlocus0
  call q_report(xnl_out_prt)
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a,f10.3)') 'Gravitational acceleration:',q_grav
  call q_report(xnl_out_prt)
!  write(luq_prt,'(a,f10.3)') 'Density of water          :',q_rhow
!  write(luq_prt,'(a,f10.2)') 'Power spectral tail E(f)  :',qf_tail
!  write(luq_prt,'(a,f10.2)') 'Power spectral tail N(k)  :',qk_tail
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_type==1) then
    write(q_out,'(a)') 'IQUAD = 1: Deep water'
    call q_report(xnl_out_prt)
  end if
  if(iq_type==2) then
    write(q_out,'(a)') 'IQUAD = 2: Deep water & WAM depth scaling'
    call q_report(xnl_out_prt)
  end if
  if(iq_type==3) then
    write(q_out,'(a)') 'IQUAD = 3: Direct finite depth calculation'
    call q_report(xnl_out_prt)
  end if
  write(q_out,*)
  call q_report(xnl_out_prt)
!
  write(q_out,'(a,f5.2)') 'Step size in m of BQF coding:',q_dstep
  call q_report(xnl_out_prt)
  write(q_out,*)
  call q_report(xnl_out_prt)
!
  if(iq_grid==1) then
    write(q_out,'(a)') 'Symmetric sector grid'
    call q_report(xnl_out_prt)
  end if
  if(iq_grid==2) then
    write(q_out,'(a)') 'Non-symmetric sector grid'
    call q_report(xnl_out_prt)
  end if
  if(iq_grid==3) then
    write(q_out,'(a)') 'Non-symmetric full circle grid'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_compact==0) then
    write(q_out,'(a)') 'No compacting of data along locus'
    call q_report(xnl_out_prt)
  end if
  if(iq_compact==1) then
    write(q_out,'(a)') 'Compact data along locus by eliminating zero contributions'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_dscale==0) then
    write(q_out,'(a)') 'No WAM depth scaling'
    call q_report(xnl_out_prt)
  end if
  if(iq_dscale==1) then
    write(q_out,'(a)') 'WAM depth scaling of transfer'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_screen==0) then
    write(q_out,'(a)') 'No output to screen'
    call q_report(xnl_out_prt)
  end if
  if(iq_screen>=1) then
    write(q_out,'(a)') 'Intermediate output to screen'
    call q_report(xnl_out_prt)
  end if
  if(iq_screen>=2) then
    write(q_out,'(a)') 'Intermediate output to screen + subroutine tracing'
    call q_report(xnl_out_prt)
  end if
  write(q_out,*)
  call q_report(xnl_out_prt)
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_search==0) then
    write(q_out,'(a)') 'No search is carried out for nearest QUAD grid'
    call q_report(xnl_out_prt)
  end if
  if(iq_search==1) then
    write(q_out,'(a)') 'A search is carried out for nearest QUAD grid'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_gauleg==0) then
    write(q_out,'(a)')    'Rectangular integration'
    call q_report(xnl_out_prt)
  end if
  if(iq_gauleg>0) then
    write(q_out,'(a,i4)') 'Gauss-Legendre integration with N=',iq_gauleg
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_cple==1) then
    write(q_out,'(a)') 'Deep water coupling coefficient of Webb'
    call q_report(xnl_out_prt)
  end if
  if(iq_cple==2) then
    write(q_out,'(a)') 'Finite depth coupling coefficient of H&H'
    call q_report(xnl_out_prt)
  end if
  if(iq_cple==3) then
    write(q_out,'(a)') 'Finite depth coupling coefficient of Gorman'
    call q_report(xnl_out_prt)
  end if
  if(iq_cple==4) then
    write(q_out,'(a)') 'Deep water coefficient of Zakharov'
    call q_report(xnl_out_prt)
  end if
  if(iq_cple==5) then
    write(q_out,'(a)') 'Finite depth coefficient of Zakharov'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_disp==1) then
    write(q_out,'(a)') 'Deep water dispersion relation'
    call q_report(xnl_out_prt)
  end if
  if(iq_disp==2) then
    write(q_out,'(a)') 'Finite depth linear dispersion relation'
    call q_report(xnl_out_prt)
  end if
  if(iq_disp==3) then
    write(q_out,'(a)') 'Non linear finite depth dispersion'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_filt==0) then
    write(q_out,'(a)') 'Filtering of quadruplets off'
    call q_report(xnl_out_prt)
  end if
  if(iq_filt==1) then
     write(q_out,'(a)') 'Filtering of quadruplets on'
     call q_report(xnl_out_prt)
     write(q_out,*)
     call q_report(xnl_out_prt)
     write(q_out,'(a,f8.2)')  'Maximum ratio of k1 and k3        :',qf_krat
     call q_report(xnl_out_prt)
     write(q_out,'(a,f8.2)')  'Maximum directional difference    :',qf_dmax
     call q_report(xnl_out_prt)
     write(q_out,'(a,e12.3)') 'Fraction of maximum energy density:',qf_frac
     call q_report(xnl_out_prt)
  end if
!
!  write(luq_prt,*)
!  if(iq_geom==0) write(luq_prt,'(a)') 'Only directional scaling of loci'
!  if(iq_geom==1) write(luq_prt,'(a)') 'Geometric scaling of loci using R-T method'
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_locus==1) then
    write(q_out,'(a)') 'Compute locus with polar method with fixed k-step'
    call q_report(xnl_out_prt)
  end if
  if(iq_locus==2) then
    write(q_out,'(a)') 'Compute locus with polar method using adaptive k-step'
    call q_report(xnl_out_prt)
  end if
  if(iq_locus==3) then
    write(q_out,'(a)') 'Compute locus with polar method using geometric k-step'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_sym==0) then
    write(q_out,'(a)') 'Handling of symmetries disabled'
    call q_report(xnl_out_prt)
  end if
  if(iq_sym==1) then
    write(q_out,'(a)') 'Handling of symmetries enabled'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_make==1) then
    write(q_out,'(a)') 'Make quadruplet grid when necessary'
    call q_report(xnl_out_prt)
  end if
  if(iq_make==2) then
    write(q_out,'(a)') 'Always make quadruplet grid'
    call q_report(xnl_out_prt)
  end if
  if(iq_make==3) then
    write(q_out,'(a)') 'Stop after generation of quadruplet grid'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a)') 'Apply bi-linear interpotion to retrieve action density'
  call q_report(xnl_out_prt)
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_lump==0) then
    write(q_out,'(a)') 'Lumping of coefficients along locus disabled'
    call q_report(xnl_out_prt)
  end if
  if(iq_lump>0) then
    write(q_out,'(a)') 'Lumping of coefficients along locus enabled'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_mod==0) then
    write(q_out,'(a)') '?X? Spacing of point along locus as initially computed'
    call q_report(xnl_out_prt)
  end if
  if(iq_mod==1) then
    write(q_out,'(a)') 'Equidistant spacing of points along locus'
    call q_report(xnl_out_prt)
  end if
!
  write(q_out,*)
  call q_report(xnl_out_prt)
  if(iq_trace==0) then
    write(q_out,'(a)') 'Subroutine tracing disabled'
    call q_report(xnl_out_prt)
  end if
  if(iq_trace>0) then
    write(q_out,'(a)') 'Subroutine tracing enabled'
    call q_report(xnl_out_prt)
  end if
!
!
!
!
  write(q_out,*)
  call q_report(xnl_out_prt)
!
!  if(iq_disp==1 .and. iq_start==2) then
!    write(luqprt,'(a)') 'Start point for locus according to Resio&Tracy'
!  else
!    write(luqprt,'(a)') 'Start point for locus equal to k3'
!  end if
  write(q_out,*)
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)') 'Level of printed output        :',iq_prt
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)') 'Level of logging output        :',iq_log
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)') 'Level of test output           :',iq_test
  call q_report(xnl_out_prt)
  write(q_out,'(a,i4)') 'Level of trace output          :',iq_trace
  call q_report(xnl_out_prt)
  write(q_out,'(a)')   '----------------------------------------------'
  call q_report(xnl_out_prt)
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
if(iq_screen >= 1) then
  write(q_out,'(a)') 'Q_XNL4V4: Checking interaction grid '
  call q_report(xnl_out_scr)
end if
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
if(iq_screen>=2) then
  write(q_out,'(a)') 'Q_XNL4V4: Main computation ended'
  call q_report(xnl_out_scr)
end if
!
call q_stack('-q_xnl4v4')
!
return
end subroutine
!
end module
