
c***********************************************************************
      subroutine hdnlro
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q2,q3,hro,dens
      implicit none
      integer :: ic,jc,kc
      integer :: kpp,km,kp,jp,jmm,jpp,ipp,imm
      real    :: h32,h33 
c
c     h term for the q3 momentum equation at i+1/2,j+1/2,k
c

cm      do 30 kc=1,n3m
      do kc=kstart,kend
      km=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(jc,jp,jmm,jpp,ic,ipp,imm,h32,h33)
      do jc=1,n2m
      jp=jc+1
      jmm=jmv(jc)
      jpp=jpv(jc)
      do ic=1,n1m
      imm=imv(ic)
      ipp=ipv(ic)
c
c
c    rho q2 term
c
c
c            1    d  rho q_r 
c           ---  -----------
c            r    d   r      
c
      h32=(q2(ic,jp,kc)*(dens(ic,jpp,kc)+dens(ic,jc,kc))-
     %     q2(ic,jc,kc)*(dens(ic,jc,kc)+dens(ic,jmm,kc))
     %    )*udx2rm(jc)*0.5d0
c
c    rho q3 term
c
c
c                 d  rho q_x 
c                -----------
c                 d   x      
c
      h33=(q3(ic,jc,kp)*(dens(ic,jc,kpp)+dens(ic,jc,kc))-
     %     q3(ic,jc,kc)*(dens(ic,jc,kc)+dens(ic,jc,km))
     %    )*udx3m(kc)*0.5d0
c
      hro(ic,jc,kc)=-(h32+h33)+1.0/pec
c
!$OMP END PARALLEL DO
      enddo
      enddo
      enddo

      return
      end
