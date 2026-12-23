!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: TimeMarcher.F90                                !
!    CONTAINS: subroutines TimeMarcher, PrintChecksum     !
!                                                         !
!    PURPOSE: Advance all fields by one time step dt      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     The following equations are solved in each of the nsst substeps
!     (H: non-linear terms, P: pressure, Q: velocities, Q~: provisional
!     velocities, not divergence free):
!
!      Q~ - Q(n)                                               alp
!      --------- = -alp*grad(P(n)) + gam*H(n) + rho*H(n-1) + ------- lapl(Q~ + Q(n))
!         dt                                                  2 Re
!
!     The terms H are computed in ExplicitTerms*, the others in
!     ImplicitAndUpdate*, which also invert the implicit operator. Q~ is
!     projected onto a solenoidal field with the scalar Phi:
!
!      lapl(Phi) = div(Q~)/(alp*dt)     CalcLocalDivergence and
!                                       SolvePressureCorrection
!      Q(n+1) = Q~ - alp*dt*grad(Phi)                    CorrectVelocity
!      P(n+1) = P(n) + Phi - alp*dt/(2 Re)*lapl(Phi)     CorrectPressure
!
!     The temperature is advanced in the same way, without projection.
!     The azimuthal convection is implicit and linearised, because of the
!     small cells near the axis: it does not limit the time step.
!
!     Reference: R. Verzicco and P. Orlandi, "A finite-difference scheme
!     for three-dimensional incompressible flows in cylindrical
!     coordinates", J. Comput. Phys. 123, 402-414 (1996).

      subroutine TimeMarcher
      use param
      use mpi_param, only: kstart,kend
      use exchange
      use local_arrays
      implicit none
      integer :: ns

      beta=dt/ren*0.5d0

      do ns=1,nsst
        al=alm(ns)
        ga=gam(ns)
        ro=rom(ns)

        call ExplicitTermsQT
        call ExplicitTermsQR
        call ExplicitTermsQZ
        call ExplicitTermsTemp
        if(iodebug.eq.1) then
          call PrintChecksum('dq   ',n1,n2,dq(:,:,kstart:kend))
          call PrintChecksum('dph  ',n1+1,n2,dph(:,:,kstart:kend))
          call PrintChecksum('qcap ',n1,n2,qcap(:,:,kstart:kend))
          call PrintChecksum('hro  ',n1,n2,hro(:,:,kstart:kend))
        endif
!
!     provisional velocities. The updated qt (and dq) enter the
!     azimuthal convection of the other components.
!
        call ImplicitAndUpdateQT
        call update_lower_ghost(n1,n2,qt)
        call update_lower_ghost(n1,n2,dq)
        call ImplicitAndUpdateQR
        call ImplicitAndUpdateQZ
        call update_upper_ghost(n1,n2,qz)
!
!     projection
!
        call CalcLocalDivergence
        if(iodebug.eq.1) &
          call PrintChecksum('div  ',n1+1,n2,dph(:,:,kstart:kend))
        call SolvePressureCorrection
        call update_both_ghosts(n1+1,n2,dph)
        call CorrectVelocity
        call update_both_ghosts(n1,n2,qt)
        call update_both_ghosts(n1,n2,qr)
        call update_both_ghosts(n1,n2,qz)
!
!     temperature, with the new velocity, and pressure
!
        call ImplicitAndUpdateTemp
        call update_both_ghosts(n1,n2,temp)
        call CorrectPressure
        call update_lower_ghost(n1,n2,pr)
        if(iodebug.eq.1) then
          call PrintChecksum('qt   ',n1,n2,qt(:,:,kstart:kend))
          call PrintChecksum('qr   ',n1,n2,qr(:,:,kstart:kend))
          call PrintChecksum('qz   ',n1,n2,qz(:,:,kstart:kend))
          call PrintChecksum('temp ',n1,n2,temp(:,:,kstart:kend))
          call PrintChecksum('pr   ',n1,n2,pr(:,:,kstart:kend))
        endif

      enddo

      return
      end subroutine TimeMarcher

!==============================================================================
!     Print the sum of a field over all cells (debug = 1). The sums should
!     not depend on the number of processes, except for round-off.

      subroutine PrintChecksum(name,nx,ny,q)
      use param
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      character(*), intent(in) :: name
      integer, intent(in) :: nx,ny
      real(dp), intent(in) :: q(nx,ny,kstart:kend)
      real(dp) :: mysum,qsum

      mysum=sum(q(1:nth,1:nr,:))
      call MPI_REDUCE(mysum,qsum,1,MDP,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      if(myid.eq.0) write(6,*) 'checksum ',name,qsum

      return
      end subroutine PrintChecksum
