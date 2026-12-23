!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: main.F90                                       !
!    CONTAINS: program main                               !
!                                                         !
!    PURPOSE: DNS of internally heated, optionally        !
!     rotating, convection in a cylinder: set-up and main !
!     time loop                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     The Navier-Stokes equations (Boussinesq approximation) and the
!     temperature equation are solved in cylindrical coordinates with
!     second-order finite differences on a staggered grid. Time is
!     advanced with a fractional step method: low-storage third-order
!     Runge-Kutta (or Adams-Bashforth) for the explicit terms, implicit
!     viscous terms. See TimeMarcher.F90 for the scheme.
!
!     Variables:
!       qt = v_theta      at the theta face of the cell
!       qr = r*v_r        at the r face; r*v_r is regular at the axis
!       qz = v_z          at the z face
!       temp              temperature, at the cell centre
!       pr, dph           pressure and its correction, at the centre
!
!     Original code by Roberto Verzicco and Paolo Orlandi, Universita'
!     "La Sapienza" di Roma. MPI parallelisation by Mohammad Emran, TU
!     Ilmenau. HDF5 input/output, statistics and later changes by Rodolfo
!     Ostilla Monico (RO) and Erwin van der Poel (EP).

      program main
      use param
      use mpih
      use exchange
      use local_arrays, only: qt,qr,qz,temp
      implicit none
      integer :: nt,ntstf,errorcode
      real(dp) :: instCFL,dmax,ti(2),tin(3)

      call MPI_INIT(ierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD, numtasks, ierr)
      tin(1) = MPI_WTIME()

      nt = 0
!$OMP PARALLEL REDUCTION(+:nt)
      nt = nt+1
!$OMP END PARALLEL
      if(myid.eq.master) then
        write(6,*) 'MPI tasks=', numtasks
        write(6,*) 'OMP threads per task=', nt
      endif

      call ReadInputFile

      if(myid.eq.master) then
        write(6,112) 2.d0*r0/alx3
  112   format(//,20x,'INTERNALLY HEATED CONVECTION IN A CYLINDER',//, &
         10x,'with aspect ratio D/H = ',f7.3)
        write(6,202) ray,pra,usek
  202   format(/,5x,'Parameters: ',' Ra=',e10.3,' Pr= ',e10.3, &
         ' 1/Ek= ',e10.3)
        if(idtv.eq.1) then
          write(6,204) cflmax
  204     format(/,5x,'Variable dt and fixed cfl= ',e11.4)
        else
          write(6,205) dt,cfllim
  205     format(/,5x,'Fixed dt= ',e11.4,' and maximum cfl=',e11.4)
        endif
      endif

      call mpi_workdistribution
      call InitArrays
      call OpenLogs
      call HdfStart
      call InitTimeMarchScheme
      call CreateGrid
      call WriteGridInfo
      call InitPressureSolver
      call SetTempBCs
      if(iostats.eq.1) call InitStats
      if(ioslices.eq.1) call InitSlabDump
      if(iomovie.eq.1) call InitDump3D

      if(myid.eq.master) then
        write(6,754) nth,nr,nz
  754   format(/,5x,'grid resolution: ',' nth= ',i5,' nr= ',i5, &
         ' nz= ',i5)
        write(6,755) 1.d0/dx1,1.d0/dx2,1.d0/dx3,dt,ntst
  755   format(/,2x,'dtheta=',e10.3,' dr=',e10.3,' dz=',e10.3, &
         ' dt=',e10.3,' ntst=',i10,/)
      endif
!
!     read or create the initial fields
!
      time=0.d0
      ntime=0
      vmax=0.d0
      if(nread.eq.0) then
        if(myid.eq.master) write(6,*) 'Creating initial condition'
        call CreateInitialConditions
      else
        if(myid.eq.master) write(6,*) 'Reading initial condition', &
                                      ' from file'
        call ReadFlowField
!       on a restart tmax counts from the restart time
        tmax=tmax+time
      endif
      call update_both_ghosts(n1,n2,qt)
      call update_both_ghosts(n1,n2,qr)
      call update_both_ghosts(n1,n2,qz)
      call update_both_ghosts(n1,n2,temp)

      call CheckDivergence(dmax)
      tin(2) = MPI_WTIME()
      if(myid.eq.master) then
        write(6,*) 'initial maximum divergence ',dmax
        write(6,*) 'Initialization Time = ',tin(2)-tin(1),' sec.'
      endif
!
!  ********* starts the time dependent calculation ***
!
      errorcode = 0
      ntstf = ntst
      do ntime=1,ntstf

        ti(1) = MPI_WTIME()
!
!     time step from the CFL number (not on the first step, which takes
!     dt from the input), or check of the CFL number for a fixed one
!
        call CalcMaxCFL(instCFL)
        if(idtv.eq.1) then
          if(ntime.ne.1) then
            if(instCFL*dtmax.gt.cflmax) then
              dt=cflmax/instCFL
            else
              dt=dtmax
            endif
          endif
          if(.not.(dt.ge.1.0d-6)) errorcode = 166
        else
          if(.not.(instCFL*dt.le.cfllim)) errorcode = 165
        endif
        if(errorcode.ne.0) exit

        call TimeMarcher
        time=time+dt
!
!     averages every tout; statistics from tsta on
!
        if(ntime.gt.1.and.mod(time,tpin).lt.dt) then
          call GlobalQuantities
          if(time.ge.tsta) then
            if(iostats.eq.1) call CalcStats
            if(iodiss.eq.1) call CalcDissipationNu
          endif
        endif
!
!     probes and slices every tframe from tsta on, 3D fields every tframe
!
        if(mod(time,tframe).lt.dt) then
          if(ioslices.eq.1.and.ntime.gt.1.and.time.ge.tsta) &
            call SlabDump
          if(iomovie.eq.1) call Dump3DFiles
        endif
!
!     checks on the first step and every tout; written so that a NaN
!     fails them
!
        if(ntime.eq.1.or.mod(time,tpin).lt.dt) then
          call CheckMaxVel
          call CalcMaxCFL(instCFL)
          call CheckDivergence(dmax)
          call CalcPlateNu
          if(mod(time,tpin).lt.dt) call WriteLogs(instCFL*dt)
          if(.not.(maxval(vmax).le.1000.d0)) then
            errorcode = 266
          else if(.not.(dmax.le.resid)) then
            errorcode = 169
          endif
        endif

        ti(2) = MPI_WTIME()
        if(myid.eq.master) write(6,'(a,i9,a,es13.5,a,es11.3,a,f9.4,a)') &
          ' NTIME =',ntime,'  T =',time,'  DT =',dt, &
          '  Iteration Time =',ti(2)-ti(1),' sec.'

        if(errorcode.eq.0) then
          if(time.gt.tmax) then
            errorcode = 333
          else if(ti(2)-tin(1).gt.walltimemax) then
            errorcode = 334
          else if(ntime.eq.ntstf) then
            errorcode = 555
          endif
        endif
!     the clocks differ, so all processes follow rank 0
        call MPI_BCAST(errorcode,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
        if(errorcode.ne.0) exit

      enddo

      call QuitRoutine(tin,dmax,errorcode)

      end program main
