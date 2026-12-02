module serv_xnl4v5
!------------------------------------------------------------------------------
!  Service routines of the Xnl library (G. Ph. van Vledder)
!
!  01/12/2026  Y_GAULEG, Z_INTP1, Z_POLYAREA and Z_ROOT2 removed. They are
!              translated to C++ in xnl4v5_grid.cpp, where the possible
!              bugs of the Fortran code are documented.
!  01/12/2026  Z_CMPCG, Z_STEPS and Z_WNUMB removed. They are translated to
!              C++ in xnl4v5_physics.cpp (used by Q_INIT, xnl4v5_init.cpp).
!------------------------------------------------------------------------------
contains

!
!
!
!
!-----------------------------------------------------------------------------!
subroutine z_upper(str)
!-----------------------------------------------------------------------------!
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant van Vledder
!   |   +---+
!   |   | +---+  Creation date:  July 3,1998
!   +---+ |   |  Last Update:
!         +---+
!
!  0. Update history
!
!  1. Purpose
!
!     Transform all lower capitals to UPPER CAPITALS in string STR
!
!  2. Method
!
!  3. Parameter list
!
!     Name    I/O  Type  Description
!
implicit none
character(len=*), intent(inout) :: str  ! Character string to be converted
!
!  4. Subroutines used
!
!  5. Error messages
!
!  6. Remarks
!
integer nlen
integer i,ial,iau,izl
!
nlen = len(str)
!
ial = ichar('a')
iau = ichar('A')
izl = ichar('z')
!
do i=1,nlen
  if(ichar(str(i:i)) >= ial.and. ichar(str(i:i)) <= izl) then
    str(i:i) = char(ichar(str(i:i))-ial+iau)
  end if
end do
!
return
end subroutine
!
end module
