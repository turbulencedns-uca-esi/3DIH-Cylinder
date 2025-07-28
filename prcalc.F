
************************************************************************
c   this subroutine performs the calculation of the pressure.
c   this depends on the fractional step
c
      subroutine prcalc
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: pr,dph
      implicit none
      integer :: kp,km,jm,jp,im,ip,ic,jc,kc
      real    :: be
c
c    the pressure is evaluated at the center of the box.
c
c     p^{n+1} = p^{n} + phi^{n+1} - b * Nabla^2 phi^{n+1}
c
      be=al*beta
cm      do 1 kc=1,n3m
      do kc=kstart,kend
        kp=kpv(kc)
        km=kmv(kc)
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,im,ip,jm,jc,jp) 
        do jc=1,n2m
          jm=jmv(jc)
          jp=jpv(jc)
            do ic=1,n1m
              ip=ipv(ic)
              im=imv(ic)
              pr(ic,jc,kc)=pr(ic,jc,kc)+dph(ic,jc,kc)-be*(
     %        (dph(ip,jc,kc)-2.d0*dph(ic,jc,kc)+dph(im,jc,kc))*
     %         udx1qm(jc) +
     %        (dph(ic,jc,kp)*apphk(kc)
     %        +dph(ic,jc,kc)*acphk(kc)
     %        +dph(ic,jc,km)*amphk(kc)) +
     %        (dph(ic,jp,kc)*apphj(jc)
     %        +dph(ic,jc,kc)*acphj(1,jc)
     %        +dph(ic,jm,kc)*amphj(jc))                    )
!$OMP  END PARALLEL DO
      enddo
      enddo
      enddo
      return
      end
c
c
