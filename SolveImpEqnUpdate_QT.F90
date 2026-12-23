!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolveImpEqnUpdate_QT.F90                       !
!    CONTAINS: subroutine SolveImpEqnUpdate_QT            !
!                                                         !
!    PURPOSE: Invert the implicit equation for the        !
!     azimuthal velocity as three tridiagonal factors     !
!     (theta, r, z) and update qt. dq returns             !
!     qt(new)+qt(old), used by the azimuthal convection   !
!     of the other variables                              !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpEqnUpdate_QT
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,dq,rhs
      implicit none
      integer :: im,ip,ic,jc,kc
      real(dp) :: ugmmm,ugm2,betadx,betanl
      real(dp), dimension(nr,nth) :: amil,acil,apil,fil
!
!     theta: viscous term and linearised d(qt qt)/dtheta
!
      betadx=beta*al
      betanl=dt*dx1*al*0.25d0

!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(ic,jc,kc,im,ip,ugmmm,ugm2,amil,acil,apil,fil)
      do kc=kstart,kend
        do jc=1,nr
          ugmmm=betadx*udx1qm(jc)
          ugm2=betanl*usrm(jc)
          do ic=1,nth
            im=imv(ic)
            ip=ipv(ic)
            apil(jc,ic)=-ugmmm+ugm2*(qt(ip,jc,kc)+qt(ic,jc,kc))
            amil(jc,ic)=-ugmmm-ugm2*(qt(im,jc,kc)+qt(ic,jc,kc))
            acil(jc,ic)=1.d0+ugmmm*2.d0+ugm2*(qt(ip,jc,kc)-qt(im,jc,kc))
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

      call SolveImpRadial(1,nr,betadx,am1j,ac1j,ap1j)

      call SolveImpAxial(1,betadx,am3sk,ac3sk,ap3sk)

      do kc=kstart,kend
        do jc=1,nr
          do ic=1,nth
            dq(ic,jc,kc)=2.d0*qt(ic,jc,kc)+rhs(ic,jc,kc)
            qt(ic,jc,kc)=qt(ic,jc,kc)+rhs(ic,jc,kc)
          enddo
        enddo
      enddo

      return
      end subroutine SolveImpEqnUpdate_QT
