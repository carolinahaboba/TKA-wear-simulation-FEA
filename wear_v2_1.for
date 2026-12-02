c=======================================================================
c  wear_v2_1.for  -  UHMWPE wear for TKA force-control simulation
c  version 2.1 (20 Nov 2026): same as wear_v2.for except that
c  frictional work in the setup steps no longer enters the
c  orientation angle (found by code verification test T12).
c
c  Rewrite of wear.for. Same wear law, same constants:
c
c     dh = ( Wperp/dworkx + Wpar/dworky ) * cycles_per_step
c
c  Wperp, Wpar = frictional work per unit area (shear * slip) done
c  across / along the polymer orientation angle theta at the node.
c
c  Changes with respect to wear.for
c   1. theta is computed here, per node, as the principal direction
c      of frictional work over the previous cycle step. InitState.txt
c      is no longer used.
c   2. the "thata0" typo and the angle wrapping are gone (only
c      sin**2 and cos**2 of the angle are needed).
c   3. node arrays hold maxn nodes and are bounds-checked.
c   4. the first increment after a gap (setup steps) no longer adds
c      the slip accumulated during the setup steps as wear.
c   5. wear direction: kdir = 0  legacy, depth applied along -Z
c                      kdir = 1  along -Z, scaled by 1/nz so that the
c                                recession normal to the surface
c                                equals the wear depth
c   6. everything is double precision, lines are <= 72 columns.
c   7. settings are read from wear_params.txt in the job directory.
c   8. a per-node table is written at the end of every cycle step:
c      wear_state_stepNNN.csv
c
c  Field variables (UFIELD): FV1 = wear depth, FV2 = theta (deg),
c  both multiplied by fvscal (2.0 in wear.for).
c
c  Run with threads, not MPI:  cpus=N mp_mode=threads
c  Restart is not supported.
c=======================================================================
c
      subroutine umeshmotion(uref,ulocal,node,nndof,lnodetype,
     $     alocal,ndim,time,dtime,pnewdt,kstep,kinc,kmeshsweep,
     $     jmatyp,jgvblock,lsmooth)
c
      include 'aba_param.inc'
c
      parameter (maxn=1000000)
      common /kwstate/ slip1o(maxn),slip2o(maxn),weartot(maxn),
     $     theta(maxn),wka(maxn),wkb(maxn),wperp(maxn),wpar(maxn)
      common /kwint/ kstepl(maxn),kincl(maxn)
      common /kwpar/ cycstep,dworkx,dworky,fvscal,kfirst,kpmo,kdir
c
      parameter (nelemmax=100)
      dimension ulocal(*),time(2),alocal(ndim,*)
      dimension jgvblock(*),jmatyp(*)
      dimension jelemlist(nelemmax),jelemtype(nelemmax)
      dimension array(15),array2(15)
      logical contig
c
      lsmooth = 0
c
c     only the first mesh sweep does anything. wear.for gave zero
c     wear on later sweeps too, because the stored slip had already
c     been updated on sweep 0.
      if (kmeshsweep.ne.0) return
c
      if (node.lt.1 .or. node.gt.maxn) then
         write(7,*) 'WEAR_V2 ERROR: node label ',node,
     $        ' outside 1..maxn. Increase maxn in wear_v2.for.'
         call xit
      end if
c
      nelems = nelemmax
      call getnodetoelemconn(node,nelems,jelemlist,jelemtype,
     $     jrcd,jgvblock)
c
      jtyp = 0
      cs1 = 0.d0
      cs2 = 0.d0
      s1 = slip1o(node)
      s2 = slip2o(node)
      call getvrmavgatnode(node,jtyp,'CSTRESS',array,jrcd1,
     $     jelemlist,nelems,jmatyp,jgvblock)
      call getvrmavgatnode(node,jtyp,'CDISP',array2,jrcd2,
     $     jelemlist,nelems,jmatyp,jgvblock)
      if (jrcd1.eq.0 .and. jrcd2.eq.0) then
         cs1 = array(2)
         cs2 = array(3)
         s1 = array2(2)
         s2 = array2(3)
      end if
c
c     is the stored slip from the increment just before this one?
      contig = .false.
      if (kstep.eq.kstepl(node) .and. kinc.eq.kincl(node)+1)
     $     contig = .true.
      if (kstep.eq.kstepl(node)+1 .and. kinc.eq.1)
     $     contig = .true.
c
      if (contig) then
         ds1 = s1 - slip1o(node)
         ds2 = s2 - slip2o(node)
         dslip = sqrt(ds1*ds1 + ds2*ds2)
         tau = sqrt(cs1*cs1 + cs2*cs2)
         dw = tau*dslip
c        v2.1: work done in the setup steps (before the orientation
c        cycle, step kfirst-1) is ignored, so that it cannot enter
c        the orientation computed at the end of that cycle.
         if (dw.gt.0.d0 .and. kstep.ge.kfirst-1) then
c           sliding direction from the shear traction (as wear.for)
            phi = atan2(cs2,cs1)
            csa = phi - theta(node)
            dwpe = dw*sin(csa)**2
            dwpa = dw*cos(csa)**2
            wperp(node) = wperp(node) + dwpe
            wpar(node) = wpar(node) + dwpa
            wka(node) = wka(node) + dw*cos(2.d0*phi)
            wkb(node) = wkb(node) + dw*sin(2.d0*phi)
c
            if (kstep.ge.kfirst) then
               wear = (dwpe/dworkx + dwpa/dworky)*cycstep
               fac = 1.d0
               if (kdir.eq.1) then
                  anz = alocal(3,ndim)
                  if (anz.gt.0.2d0) fac = 1.d0/anz
               end if
c              displacement (0,0,-wear*fac) in global axes,
c              expressed in the local system alocal
               do k = 1, ndim
                  ulocal(k) = ulocal(k) - alocal(3,k)*wear*fac
               end do
               weartot(node) = weartot(node) + wear
            end if
         end if
      end if
c
      slip1o(node) = s1
      slip2o(node) = s2
      kstepl(node) = kstep
      kincl(node) = kinc
c
      return
      end
c
c=======================================================================
c
      subroutine ufield(field,kfield,nsecpt,kstep,kinc,time,node,
     $     coords,temp,dtemp,nfield)
c
      include 'aba_param.inc'
c
      parameter (maxn=1000000)
      common /kwstate/ slip1o(maxn),slip2o(maxn),weartot(maxn),
     $     theta(maxn),wka(maxn),wkb(maxn),wperp(maxn),wpar(maxn)
      common /kwpar/ cycstep,dworkx,dworky,fvscal,kfirst,kpmo,kdir
c
      dimension field(nsecpt,nfield),time(2),coords(3),
     $     temp(nsecpt),dtemp(nsecpt)
      parameter (pi=3.14159265358979324d0)
c
      if (node.lt.1 .or. node.gt.maxn) return
      val = 0.d0
      if (kfield.eq.1) then
         val = weartot(node)*fvscal
      else if (kfield.eq.2) then
         th = theta(node)
         if (th.gt.0.5d0*pi) th = th - pi
         val = th*(180.d0/pi)*fvscal
      end if
      do k = 1, nsecpt
         field(k,1) = val
      end do
c
      return
      end
c
c=======================================================================
c
      subroutine uexternaldb(lop,lrestart,time,dtime,kstep,kinc)
c
      include 'aba_param.inc'
c
      parameter (maxn=1000000)
      common /kwstate/ slip1o(maxn),slip2o(maxn),weartot(maxn),
     $     theta(maxn),wka(maxn),wkb(maxn),wperp(maxn),wpar(maxn)
      common /kwint/ kstepl(maxn),kincl(maxn)
      common /kwpar/ cycstep,dworkx,dworky,fvscal,kfirst,kpmo,kdir
c
      dimension time(2)
      parameter (pi=3.14159265358979324d0)
      character*256 outdir
      character*512 fname
      character*3 cstep
      logical lexist
c
      call getoutdir(outdir,lenout)
c
c-----------------------------------------------------------------------
c     start of the analysis: defaults, parameter file, zero state
c-----------------------------------------------------------------------
      if (lop.eq.0) then
c        defaults = values hard-coded in wear.for
         cycstep = 1.0d6
         dworkx = 35740000.d0
         dworky = 385500005.55d0
         fvscal = 2.d0
         kfirst = 6
         kpmo = 1
         kdir = 1
c
         fname = outdir(1:lenout)//'/wear_params.txt'
         inquire(file=fname,exist=lexist)
         if (lexist) then
            open(unit=105,file=fname,status='old',action='read')
            read(105,*,err=900,end=900) cycstep
            read(105,*,err=900,end=900) dworkx
            read(105,*,err=900,end=900) dworky
            read(105,*,err=900,end=900) kfirst
            read(105,*,err=900,end=900) kpmo
            read(105,*,err=900,end=900) kdir
            read(105,*,err=900,end=900) fvscal
            close(105)
         else
            write(7,*) 'WEAR_V2 WARNING: wear_params.txt not found,',
     $           ' using the wear.for defaults.'
         end if
         write(7,*) 'WEAR_V2 cycles per step  =',cycstep
         write(7,*) 'WEAR_V2 dworkx, dworky   =',dworkx,dworky
         write(7,*) 'WEAR_V2 first wear step  =',kfirst
         write(7,*) 'WEAR_V2 kpmo, kdir       =',kpmo,kdir
         write(7,*) 'WEAR_V2 fvscal           =',fvscal
c
         do i = 1, maxn
            slip1o(i) = 0.d0
            slip2o(i) = 0.d0
            weartot(i) = 0.d0
            theta(i) = 0.5d0*pi
            wka(i) = 0.d0
            wkb(i) = 0.d0
            wperp(i) = 0.d0
            wpar(i) = 0.d0
            kstepl(i) = -99
            kincl(i) = -99
         end do
      end if
c
      if (lop.eq.4) then
         write(7,*) 'WEAR_V2 ERROR: restart is not supported.'
         call xit
      end if
c
c-----------------------------------------------------------------------
c     end of a step: write the node table, update theta, reset work
c-----------------------------------------------------------------------
      if (lop.eq.6 .and. kstep.ge.kfirst-1) then
         write(cstep,'(i3.3)') kstep
         fname = outdir(1:lenout)//'/wear_state_step'//cstep//'.csv'
         open(unit=106,file=fname,status='unknown')
         write(106,'(a)')
     $      'node,wear_mm,theta_deg,work_perp,work_par'
         do i = 1, maxn
            if (wperp(i)+wpar(i).gt.0.d0 .or.
     $           weartot(i).gt.0.d0) then
               write(106,'(i9,4(a1,es16.8))') i,',',weartot(i),
     $              ',',theta(i)*180.d0/pi,',',wperp(i),',',wpar(i)
            end if
         end do
         close(106)
c
c        kpmo = 1: theta follows the last cycle, every step
c        kpmo = 0: theta is set once, by the conditioning cycle
         do i = 1, maxn
            if (kpmo.eq.1 .or. kstep.eq.kfirst-1) then
               amp = sqrt(wka(i)*wka(i) + wkb(i)*wkb(i))
               if (amp.gt.1.d-12) then
                  th = 0.5d0*atan2(wkb(i),wka(i))
                  if (th.lt.0.d0) th = th + pi
                  theta(i) = th
               end if
            end if
            wka(i) = 0.d0
            wkb(i) = 0.d0
            wperp(i) = 0.d0
            wpar(i) = 0.d0
         end do
      end if
c
      return
c
 900  write(7,*) 'WEAR_V2 ERROR: cannot read wear_params.txt'
      call xit
      return
      end
