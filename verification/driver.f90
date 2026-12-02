! driver.f90 - stand-alone driver for the wear subroutine (wear_v2_1.for) (code verification, no Abaqus needed)
! Replaces the Abaqus utility routines by stubs and feeds the subroutine a contact
! history read from case.in. Used by run_code_verification.py.
!
! case.in:  line 1: tilt_deg  fvscal
!           then one line per increment: kstep kinc cshear1 cshear2 cslip1 cslip2
!           (cslip = accumulated slip, as Abaqus CDISP gives it)
! case.out: one line per increment: kstep kinc dz_sweep0 dz_sweep1 max_inplane_motion
!           one line per step:      STEP kstep FV1 FV2
module stub
  real(8) :: cst(3), cds(3)
end module
subroutine getnodetoelemconn(node,nelems,jl,jt,jrcd,jg)
  integer jl(*),jt(*),jg(*); nelems=1; jrcd=0
end
subroutine getvrmavgatnode(node,jtyp,var,array,jrcd,jl,nelems,jm,jg)
  use stub
  character*(*) var; real(8) array(15); integer jl(*),jm(*),jg(*)
  array=0; jrcd=0
  if (var(1:5).eq.'CSTRE') array(1:3)=cst
  if (var(1:5).eq.'CDISP') array(1:3)=cds
end
subroutine getoutdir(o,l)
  character*256 o; o='.'; l=1
end
subroutine xit
  stop 'XIT'
end
program verify
  use stub
  implicit real*8(a-h,o-z)
  real(8) ulocal(3), alocal(3,3), time(2), ug(3), field(1,1), coords(3), temp(1), dtemp(1)
  integer jm(1), jg(1)
  pi=4*atan(1.d0); node=7
  open(11,file='case.in',status='old'); open(12,file='case.out',status='unknown')
  read(11,*) tilt, fvs
  an=tilt*pi/180
  ! local system: columns 1,2 tangent, column 3 = surface normal tilted by "tilt" about X
  alocal=0; alocal(1,1)=1; alocal(2,2)=cos(an); alocal(3,2)=-sin(an); alocal(2,3)=sin(an); alocal(3,3)=cos(an)
  time=0
  call uexternaldb(0,0,time,0.d0,0,0)
  klast=-1; kinclast=0
  do
    read(11,*,iostat=ios) kstep,kinc,c1,c2,s1,s2
    if (ios.ne.0) exit
    if (klast.ge.0 .and. kstep.ne.klast) call endstep(klast,kinclast)
    cst=(/1.d0,c1,c2/); cds=(/0.d0,s1,s2/)
    dz0=0; dz1=0; amax=0
    do ks=0,1
      ulocal=0
      call umeshmotion(uref,ulocal,node,3,0,alocal,3,time,1.d-2,pn,kstep,kinc,ks,jm,jg,ls)
      ug=matmul(alocal,ulocal)
      if (ks.eq.0) dz0=ug(3)
      if (ks.eq.1) dz1=ug(3)
      amax=max(amax,abs(ug(1)),abs(ug(2)))
    end do
    write(12,'(2i6,3es26.17)') kstep,kinc,dz0,dz1,amax
    klast=kstep; kinclast=kinc
  end do
  if (klast.ge.0) call endstep(klast,kinclast)
contains
  subroutine endstep(k,ki)
    integer k,ki
    call ufield(field,1,1,k,ki,time,node,coords,temp,dtemp,1); f1=field(1,1)
    call uexternaldb(6,0,time,0.d0,k,ki)
    call ufield(field,2,1,k,ki,time,node,coords,temp,dtemp,1); f2=field(1,1)
    write(12,'(a,i6,2es26.17)') 'STEP',k,f1,f2
  end subroutine
end
