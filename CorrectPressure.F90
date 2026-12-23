!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CorrectPressure.F90                            !
!    CONTAINS: subroutine CorrectPressure                 !
!                                                         !
!    PURPOSE: Update the pressure with the correction     !
!     dph: p = p + dph - al*beta*laplacian(dph), beta =   !
!     dt/(2 Re)                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CorrectPressure
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: pr,dph
      implicit none
      integer :: kp,km,jm,jp,im,ip,ic,jc,kc
      real(dp)    :: be
!
!    the pressure is evaluated at the center of the box.
!
!     p^{n+1} = p^{n} + phi^{n+1} - b * Nabla^2 phi^{n+1}
!
      be=al*beta
      do kc=kstart,kend
        kp=kpv(kc)
        km=kmv(kc)
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,im,ip,jm,jc,jp)
        do jc=1,nr
          jm=jmv(jc)
          jp=jpv(jc)
            do ic=1,nth
              ip=ipv(ic)
              im=imv(ic)
              pr(ic,jc,kc)=pr(ic,jc,kc)+dph(ic,jc,kc)-be*( &
               (dph(ip,jc,kc)-2.d0*dph(ic,jc,kc)+dph(im,jc,kc))* &
                udx1qm(jc) + &
               (dph(ic,jc,kp)*apphk(kc) &
               +dph(ic,jc,kc)*acphk(kc) &
               +dph(ic,jc,km)*amphk(kc)) + &
               (dph(ic,jp,kc)*apphj(jc) &
               +dph(ic,jc,kc)*acphj(1,jc) &
               +dph(ic,jm,kc)*amphj(jc))                    )
      enddo
      enddo
!$OMP END PARALLEL DO
      enddo
      return
      end subroutine CorrectPressure
