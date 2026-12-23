!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolveImpEqnUpdate_QR.F90                       !
!    CONTAINS: subroutine SolveImpEqnUpdate_QR            !
!                                                         !
!    PURPOSE: Invert the implicit equation for qr = r*v_r !
!     as three tridiagonal factors (theta, r, z) and      !
!     update qr                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpEqnUpdate_QR
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,rhs
      implicit none
      integer :: ip,ic,jc,jm,kc
      real(dp) :: ugmmm,ugm2,betadx,betanl
      real(dp), dimension(2:nr,nth) :: amil,acil,apil,fil
!
!     theta: viscous term and d(qt qr)/dtheta with qt already updated
!
      betadx=beta*al
      betanl=dt*dx1*al*0.5d0*0.25d0

!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(ic,jc,jm,kc,ip,ugmmm,ugm2,amil,acil,apil,fil)
      do kc=kstart,kend
        do jc=2,nr
          jm=jc-1
          ugmmm=betadx*udx1qc(jc)
          ugm2=betanl*usrc(jc)
          do ic=1,nth
            ip=ipv(ic)
            apil(jc,ic)=-ugmmm+ugm2*(qt(ip,jc,kc)+qt(ip,jm,kc))
            amil(jc,ic)=-ugmmm-ugm2*(qt(ic,jc,kc)+qt(ic,jm,kc))
            acil(jc,ic)=1.d0+ugmmm*2.d0+ugm2*(qt(ip,jc,kc)+qt(ip,jm,kc)- &
                     qt(ic,jc,kc)-qt(ic,jm,kc))
            fil(jc,ic)=rhs(ic,jc,kc)
          enddo
        enddo
        call SolveImpTheta(nr-1,nth,amil,acil,apil,fil)
        do jc=2,nr
          do ic=1,nth
            rhs(ic,jc,kc)=fil(jc,ic)
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO
!
!     r: interior faces only; the increment is zero at the axis and wall
!
      call SolveImpRadial(2,nr,betadx,am2j,ac2j,ap2j)

      call SolveImpAxial(1,betadx,am3sk,ac3sk,ap3sk)

      do kc=kstart,kend
        do jc=2,nr
          do ic=1,nth
            qr(ic,jc,kc)=qr(ic,jc,kc)+rhs(ic,jc,kc)
          enddo
        enddo
      enddo

      return
      end subroutine SolveImpEqnUpdate_QR
