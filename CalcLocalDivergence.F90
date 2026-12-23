!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CalcLocalDivergence.F90                        !
!    CONTAINS: subroutine CalcLocalDivergence             !
!                                                         !
!    PURPOSE: Compute the divergence of the provisional   !
!     velocity, divided by al*dt: the right-hand side of  !
!     the Poisson equation. Result in dph                 !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcLocalDivergence
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,dph
      implicit none
      integer :: ic,ip,jc,jp,kc,kp
      real(dp)    :: usdtal,dqcap
!
      usdtal = 1.d0/(dt*al)

      do kc=kstart,kend
        kp=kc+1
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,ip,jc,jp,dqcap)
        do jc=1,nr
          jp=jc+1
            do ic=1,nth
              ip=ipv(ic)
              dqcap=((qt(ip,jc,kc)-qt(ic,jc,kc))*dx1 &
                     +(qr(ic,jp,kc)-qr(ic,jc,kc))*udx2m(jc))*usrm(jc) &
                     +(qz(ic,jc,kp)-qz(ic,jc,kc))*udx3m(kc)
              dph(ic,jc,kc)=dqcap*usdtal
      enddo
      enddo
!$OMP END PARALLEL DO
      enddo
      return
      end subroutine CalcLocalDivergence
