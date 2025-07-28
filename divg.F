
************************************************************************
c
c     this subroutine calculates divg(q).
c     q are the "fluxes"
c      dq1=v(theta)    dq2=v(r)*r     dq3=v(zeta)
c
      subroutine divg
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3,dph
      implicit none
      integer :: ic,ip,jc,jp,kc,kp
      real    :: usdtal,dqcap   
c
      usdtal = 1.d0/(dt*al)

cm      do 11 kc=1,n3m
      do kc=kstart,kend
        kp=kc+1
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,ip,jc,jp,dqcap)
        do jc=1,n2m
          jp=jc+1
            do ic=1,n1m
              ip=ipv(ic)
              dqcap=((q1(ip,jc,kc)-q1(ic,jc,kc))*dx1
     %              +(q2(ic,jp,kc)-q2(ic,jc,kc))*udx2m(jc))*usrm(jc)
     %              +(q3(ic,jc,kp)-q3(ic,jc,kc))*udx3m(kc)
              dph(ic,jc,kc)=dqcap*usdtal
      enddo
      enddo
!$OMP  END PARALLEL DO 
      enddo
      return
      end
c
c
c
