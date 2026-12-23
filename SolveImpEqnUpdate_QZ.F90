!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolveImpEqnUpdate_QZ.F90                       !
!    CONTAINS: subroutine SolveImpEqnUpdate_QZ            !
!                                                         !
!    PURPOSE: Invert the implicit equation for the axial  !
!     velocity as three tridiagonal factors (theta, r, z) !
!     and update qz                                       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpEqnUpdate_QZ
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qz,rhs
      implicit none
      integer :: ip,ic,jc,kc,km
      real(dp) :: ugmmm,ugm2,betadx,betanl
      real(dp), dimension(nr,nth) :: amil,acil,apil,fil
!
!     theta: viscous term and d(qt qz)/dtheta with qt already updated.
!     The plane kc=1 is the lower wall, where qz=0
!
      betadx=beta*al
      betanl=dt*dx1*al*0.5d0*0.25d0

!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(ic,jc,kc,km,ip,ugmmm,ugm2,amil,acil,apil,fil)
      do kc=max(kstart,2),kend
        km=kc-1
        do jc=1,nr
          ugmmm=betadx*udx1qm(jc)
          ugm2=betanl*usrm(jc)
          do ic=1,nth
            ip=ipv(ic)
            apil(jc,ic)=-ugmmm+ugm2*(qt(ip,jc,kc)+qt(ip,jc,km))
            amil(jc,ic)=-ugmmm-ugm2*(qt(ic,jc,kc)+qt(ic,jc,km))
            acil(jc,ic)=1.d0+ugmmm*2.d0+ugm2*(qt(ip,jc,kc)+qt(ip,jc,km)- &
                     qt(ic,jc,kc)-qt(ic,jc,km))
            fil(jc,ic)=rhs(ic,jc,kc)
          enddo
        enddo
        call SolveImpTheta(nr,nth,amil,acil,apil,fil)
        do jc=1,nr
          do ic=1,nth
            rhs(ic,jc,kc)=fil(jc,ic)
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

      call SolveImpRadial(1,nr,betadx,am3j,ac3j,ap3j)

!     z: interior faces 2..nz; the increment is zero at both walls
      call SolveImpAxial(2,betadx,am3ck,ac3ck,ap3ck)

      do kc=kstart,kend
        do jc=1,nr
          do ic=1,nth
            qz(ic,jc,kc)=qz(ic,jc,kc)+rhs(ic,jc,kc)
          enddo
        enddo
      enddo

      return
      end subroutine SolveImpEqnUpdate_QZ
