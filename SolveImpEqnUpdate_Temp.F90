!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolveImpEqnUpdate_Temp.F90                     !
!    CONTAINS: subroutine SolveImpEqnUpdate_Temp          !
!                                                         !
!    PURPOSE: Invert the implicit equation for the        !
!     temperature as three tridiagonal factors (theta, r, !
!     z) and update temp                                  !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpEqnUpdate_Temp
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,temp,rhs
      implicit none
      integer :: ip,ic,jc,kc
      real(dp) :: ugmmm,ugm2,betadx,betanl
      real(dp), dimension(nr,nth) :: amil,acil,apil,fil
!
!     theta: diffusion and d(qt T)/dtheta with the corrected qt
!
      betadx=0.5d0*al*dt/pec
      betanl=dt*dx1*al*0.25d0

!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(ic,jc,kc,ip,ugmmm,ugm2,amil,acil,apil,fil)
      do kc=kstart,kend
        do jc=1,nr
          ugmmm=betadx*udx1qm(jc)
          ugm2=betanl*usrm(jc)
          do ic=1,nth
            ip=ipv(ic)
            apil(jc,ic)=-ugmmm+ugm2*qt(ip,jc,kc)
            amil(jc,ic)=-ugmmm-ugm2*qt(ic,jc,kc)
            acil(jc,ic)=1.d0+ugmmm*2.d0+ugm2*(qt(ip,jc,kc)-qt(ic,jc,kc))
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

      call SolveImpRadial(1,nr,betadx,amscj,acscj,apscj)

      call SolveImpAxial(1,betadx,am3ssk,ac3ssk,ap3ssk)

      do kc=kstart,kend
        do jc=1,nr
          do ic=1,nth
            temp(ic,jc,kc)=temp(ic,jc,kc)+rhs(ic,jc,kc)
          enddo
        enddo
      enddo

      return
      end subroutine SolveImpEqnUpdate_Temp
