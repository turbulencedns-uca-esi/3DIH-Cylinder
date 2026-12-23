!***********************************************************************
!
!  FILE: ReadInputFile.F90
!  CONTAINS: subroutine ReadInputFile
!
!  PURPOSE: read the run parameters from input.nml (Fortran namelist),
!           or from the older bou.in and stst2.in
!
!***********************************************************************
!
!  input.nml holds the groups below, in any order; inside a group the
!  entries are name = value, in any order, and "!" starts a comment.
!  Entries left out keep the default given here; only nth, nr, nz,
!  rayleigh and dt are required. A misspelt name stops the run with a
!  message.
!
!    &grid      nth, nr, nz, radius, height, istr_r, str_r, istr_z, str_z
!    &timestep  dt, ntst, tmax, walltimemax, tout, idtv, dtmax, cflmax,
!               cfllim, resid, nsst
!    &physics   rayleigh, prandtl, inv_ekman, buoyancy
!    &walls     noslip_lower, noslip_upper, noslip_side
!    &run       nread, ireset, debug
!    &output    tframe, tsta, staread, stats, dissipation, slices,
!               movie, movie_skip
!    &probes    z_probe, r_probe, z_slab
!
!  Without input.nml the code reads bou.in in the old fixed layout, and
!  stst2.in for the probes. Either way rank 0 writes the values used to
!  input_used.nml, which can be renamed to input.nml (this converts an
!  old bou.in).

      subroutine ReadInputFile
      use param
      use stat2_param
      use mpih
      implicit none
      integer :: u, ios
      logical :: ex, missing, old
      character(len=4) :: dummy
      character(len=256) :: msg

!     entries of the old bou.in that are no longer used
      integer :: idum, icorio, ifugo, isca, nson
      real(dp) :: rdum

!     namelist entries (names as the user sees them)
      integer :: istr_r, istr_z, buoyancy
      integer :: noslip_lower, noslip_upper, noslip_side
      integer :: staread, stats, dissipation, slices, movie, movie_skip
      integer :: debug
      real(dp) :: radius, height, str_r, str_z, tout
      real(dp) :: rayleigh, prandtl, inv_ekman
      real(dp) :: z_probe(2), r_probe(3), z_slab

      namelist /grid/ nth, nr, nz, radius, height, istr_r, str_r, &
                      istr_z, str_z
      namelist /timestep/ dt, ntst, tmax, walltimemax, tout, idtv, dtmax, &
                      cflmax, cfllim, resid, nsst
      namelist /physics/ rayleigh, prandtl, inv_ekman, buoyancy
      namelist /walls/ noslip_lower, noslip_upper, noslip_side
      namelist /run/ nread, ireset, debug
      namelist /output/ tframe, tsta, staread, stats, dissipation, slices, &
                      movie, movie_skip
      namelist /probes/ z_probe, r_probe, z_slab

!     defaults (-1: required)
      nth = -1; nr = -1; nz = -1
      radius = 0.5d0; height = 1.d0
      istr_r = 0; str_r = 0.d0
      istr_z = 0; str_z = 0.d0
      dt = -1.d0
      ntst = huge(1)/2
      tmax = 1.d30
      walltimemax = 23.75d0      ! hours
      tout = 1.d0
      idtv = 1
      dtmax = -1.d0              ! -1: same as dt
      cflmax = 1.d0
      cfllim = 1.d0
      resid = 1.d-3
      nsst = 3
      rayleigh = -1.d0
      prandtl = 1.d0
      inv_ekman = 0.d0
      buoyancy = 1
      noslip_lower = 1; noslip_upper = 1; noslip_side = 1
      nread = 0; ireset = 0; debug = 0
      tframe = 1.d30
      tsta = 0.d0
      staread = 0
      stats = 1; dissipation = 1; slices = 0; movie = 0
      movie_skip = 1
      z_probe = -1.d0; r_probe = -1.d0; z_slab = -1.d0

      inquire(file='input.nml', exist=ex)
      old = .not.ex
      if(ex) then

       open(newunit=u, file='input.nml', status='old', action='read')
       missing = .false.
       call ReadGroup('grid'); if(ios.lt.0) missing = .true.
       call ReadGroup('timestep')
       call ReadGroup('physics')
       call ReadGroup('walls')
       call ReadGroup('run')
       call ReadGroup('output')
       call ReadGroup('probes')
       close(u)
       call Require(.not.missing .and. nth.gt.0 .and. nr.gt.0 .and. &
                    nz.gt.0, '&grid needs nth, nr and nz')
       call Require(rayleigh.gt.0.d0 .and. dt.gt.0.d0, &
                    'rayleigh (&physics) and dt (&timestep) are required')
       if(myid.eq.0) write(6,*) 'Parameters read from input.nml'

      else

       inquire(file='bou.in', exist=ex)
       call Require(ex, 'neither input.nml nor bou.in found')
!      in bou.in the sizes are grid points, one more than the cells
       open(newunit=u, file='bou.in', status='old', action='read')
        read(u,301) dummy
        read(u,*) nth,nr,nz,nsst,idum,nread
        nth = nth-1; nr = nr-1; nz = nz-1
        read(u,301) dummy
        read(u,*) idum,idum,idum
        read(u,301) dummy
        read(u,*) ntst,rdum,tout,tmax,ireset
        read(u,301) dummy
        read(u,*) height,istr_z,str_z
        read(u,301) dummy
        read(u,*) radius,istr_r,str_r
        read(u,301) dummy
        read(u,*) rayleigh,rdum,inv_ekman,prandtl,dt,resid,cflmax
        read(u,301) dummy
        read(u,*) noslip_lower,noslip_upper,noslip_side,ifugo,icorio, &
                  buoyancy,isca
        read(u,301) dummy
        read(u,*) tsta,staread
        read(u,301) dummy
        read(u,*) idtv,dtmax,cfllim
        read(u,301) dummy
        read(u,*) nson
        read(u,301) dummy
        read(u,*) tframe,movie_skip
301     format(a4)
       close(u)
       if(icorio.eq.0) inv_ekman = 0.d0
!      in the old code the slices were always written
       inquire(file='stst2.in', exist=ex)
       if(ex) then
        slices = 1
        open(newunit=u, file='stst2.in', status='old', action='read')
         read(u,301) dummy
         read(u,*) z_probe
         read(u,301) dummy
         read(u,*) r_probe
         read(u,301) dummy
         read(u,*) z_slab
        close(u)
       endif
       if(myid.eq.0) write(6,*) 'Parameters read from bou.in (old ', &
          'format); input_used.nml has them as a namelist'

      endif

!     defaults that depend on other entries
      if(dtmax.le.0.d0) dtmax = dt
      if(z_probe(1).lt.0.d0) z_probe(1) = 0.50d0*height
      if(z_probe(2).lt.0.d0) z_probe(2) = 0.49d0*height
      if(r_probe(1).lt.0.d0) r_probe(1) = 0.02d0*radius
      if(r_probe(2).lt.0.d0) r_probe(2) = 0.16d0*radius
      if(r_probe(3).lt.0.d0) r_probe(3) = 0.32d0*radius
      if(z_slab.lt.0.d0) z_slab = 0.25d0*height

!     check what would otherwise fail later or give wrong results
      call Require(mod(nth,2).eq.0 .and. nth.ge.4, &
                   'nth must be even and at least 4')
      call Require(nr.ge.4 .and. nz.ge.4, 'nr and nz must be at least 4')
      call Require(radius.gt.0.d0 .and. height.gt.0.d0, &
                   'radius and height must be positive')
      call Require(istr_r.eq.0 .or. istr_r.eq.7, 'istr_r must be 0 or 7')
      call Require(istr_z.eq.0 .or. istr_z.eq.6 .or. istr_z.eq.7, &
                   'istr_z must be 0, 6 or 7')
      call Require(nsst.eq.1 .or. nsst.eq.3, 'nsst must be 1 or 3')
      call Require(tout.gt.0.d0 .and. tframe.gt.0.d0, &
                   'tout and tframe must be positive')
      call Require(movie_skip.ge.1 .and. movie_skip.le.min(nth,nr,nz), &
                   'movie_skip must be between 1 and the grid size')

!     record what was used
      if(myid.eq.0) then
       open(newunit=u, file='input_used.nml', status='replace', &
            delim='apostrophe')
       write(u,'(a)') '! parameters of this run (rename to input.nml to reuse)'
       write(u, nml=grid)
       write(u, nml=timestep)
       write(u, nml=physics)
       write(u, nml=walls)
       write(u, nml=run)
       write(u, nml=output)
       write(u, nml=probes)
       close(u)
      endif

!     copy to the internal names
      rext = radius; alx3 = height
      istr = istr_r; str = str_r
      istr3 = istr_z; str3 = str_z
      ray = rayleigh; pra = prandtl; usek = inv_ekman; ibuo = buoyancy
      tpin = tout
      inslws = noslip_lower; inslwn = noslip_upper; inslwr = noslip_side
      starea = staread; factor = movie_skip
      iostats = stats; iodiss = dissipation; ioslices = slices
      iomovie = movie; iodebug = debug
      probez1 = z_probe(1); probez2 = z_probe(2)
      prober1 = r_probe(1); prober2 = r_probe(2); prober3 = r_probe(3)
      slabdumpz = z_slab
      walltimemax = walltimemax*3600.d0

!     derived quantities
      n1 = nth+1
      n2 = nr+1
      n3 = nz+1
      n1mh = nth/2+1
      pi = 2.d0*dasin(1.d0)
      r0 = rext
      ren = dsqrt(ray/pra)
      pec = dsqrt(pra*ray)
      usros = usek/ren

      call MPI_BARRIER(MPI_COMM_WORLD, ierr)

      return

      contains

!     read one group; a missing group keeps its defaults (ios<0), a
!     bad entry stops the run
      subroutine ReadGroup(name)
      character(*), intent(in) :: name
      rewind(u)
      msg = ' '
      select case(name)
       case('grid');     read(u, nml=grid,     iostat=ios, iomsg=msg)
       case('timestep'); read(u, nml=timestep, iostat=ios, iomsg=msg)
       case('physics');  read(u, nml=physics,  iostat=ios, iomsg=msg)
       case('walls');    read(u, nml=walls,    iostat=ios, iomsg=msg)
       case('run');      read(u, nml=run,      iostat=ios, iomsg=msg)
       case('output');   read(u, nml=output,   iostat=ios, iomsg=msg)
       case('probes');   read(u, nml=probes,   iostat=ios, iomsg=msg)
      end select
      if(ios.gt.0) then
       if(myid.eq.0) write(6,*) 'input.nml, group &', name, ': ', trim(msg)
       call MpiAbort
      endif
      end subroutine ReadGroup

      subroutine Require(ok, text)
      logical, intent(in) :: ok
      character(*), intent(in) :: text
      if(ok) return
      if(myid.eq.0) then
       if(old) then
        write(6,*) 'Input error (bou.in): ', text
       else
        write(6,*) 'Input error (input.nml): ', text
       endif
      endif
      call MpiAbort
      end subroutine Require

      end subroutine ReadInputFile
