
c***********************************************************************
      subroutine hdnl3
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3,qcap,dens
      implicit none
      integer :: ic,jc,kc
      integer :: km,kp,jp,jmm,jpp,ipp,imm
      real    :: h32,h33 
      real    :: densit
c
c     h term for the q3 momentum equation at i+1/2,j+1/2,k
c
cm      do 30 kc=2,n3m
      do kc=kstart,kend
        if(kc .ge. 2) then
      km=kmv(kc)
      kp=kc+1
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(jc,jp,jmm,jpp,ic,ipp,imm,h32,h33,densit)
      do jc=1,n2m
      jp=jc+1
      jmm=jmv(jc)
      jpp=jpv(jc)
      do ic=1,n1m
      imm=imv(ic)
      ipp=ipv(ic)
c
c
c    q3 q2 term
c
c
c            1    d  q_x q_r 
c           ---  -----------
c            r    d   r      
c
      h32=(((q2(ic,jp,kc)+q2(ic,jp,km))
     %     *(q3(ic,jpp,kc)+q3(ic,jc,kc)))
     %    -((q2(ic,jc,kc)+q2(ic,jc,km))
     %     *(q3(ic,jc,kc)+q3(ic,jmm,kc))))*udx2rm(jc)*0.25d0
c
c    q3 q3 term
c
c
c                 d  q_x q_x 
c                -----------
c                 d   x      
c
      h33=((q3(ic,jc,kp)+q3(ic,jc,kc))*(q3(ic,jc,kp)+q3(ic,jc,kc))
     %    -(q3(ic,jc,kc)+q3(ic,jc,km))*(q3(ic,jc,kc)+q3(ic,jc,km))
     %    )*udx3c(kc)*0.25d0
c
c  add the buoyancy term
c
            densit=(dens(ic,jc,kc)+dens(ic,jc,km))*0.5d0
c
c
      qcap(ic,jc,kc)=-(h32+h33)+densit
      enddo
      enddo
!$OMP END PARALLEL DO
        endif
      enddo

      return
      end
c
