
c***********************************************************************
c     particular care is necessary for the metric quantities in the
c     non-linear terms
c***********************************************************************
      subroutine hdnl1
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3,dq
      implicit none
      integer :: ic,jc,kc,jp,jm,ip,im
      integer :: kmm,kpp,kp,jmm,jpp,insy,insym
      real    :: h12d,h12n,h13,h12,hq1 
      real    :: q1nn,q1ss,q2e,q2w,d11q2e
      real    :: coriol,q2s1,q2s2
c
c     h term for the q1 momentum equation at i,j+1/2,k+1/2
c
cm      do 10 kc=1,n3m

      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
      do jc=2,n2m
      jmm=jmv(jc)
      jpp=jpv(jc)
      jp=jc+1
      jm=jc-1
      do ic=1,n1m
      ip=ipv(ic)
      im=imv(ic)
c
c    q1 q2 term
c
c             1   d  q_t q_r     q_t q_r
c            --- -----------  +  --------    jc > 2
c             r   d   r            r^2
c
c
      q1nn=(q1(ic,jpp,kc)+q1(ic,jc,kc))
      q1ss=(q1(ic,jc,kc)+q1(ic,jmm,kc))
      h12d=( (q2(ic,jp,kc)+q2(im,jp,kc))*q1nn
     %      -(q2(ic,jc,kc)+q2(im,jc,kc))*q1ss
     %     )*udx2rm(jc)*0.25d0
      h12n=  q1(ic,jc,kc)*usrm(jc) * (
     %                  (q2(ic,jp,kc)+q2(im,jp,kc))*usrc(jp)
     %                 +(q2(ic,jc,kc)+q2(im,jc,kc))*usrc(jc) )*0.25d0
       h12=h12d+h12n
c
c   q1 q3 term
c
c
c                 d  q_t q_x 
c                -----------
c                 d   x      
c
      h13=((q3(ic,jc,kp)+q3(im,jc,kp))*(q1(ic,jc,kpp)+q1(ic,jc,kc))
     %    -(q3(ic,jc,kc)+q3(im,jc,kc))*(q1(ic,jc,kc)+q1(ic,jc,kmm))
     %    )*udx3m(kc)*0.25d0
      hq1=h12+h13
c
c   first derivative of q2 with respect to x1
c
c
c              2      d  q_r / r
c            ------  -----------
c            Re r^2   d   t      
c
      q2e=(q2(ic,jp,kc)*usrc(jp)+q2(ic,jc,kc)*usrc(jc))*0.5d0
      q2w=(q2(im,jp,kc)*usrc(jp)+q2(im,jc,kc)*usrc(jc))*0.5d0
      d11q2e=(q2e-q2w)*udx1vis1(jc)
c
c   coriolis term
c
c
c              1      q_r 
c           - -----  -----
c              Ro      r      
c
      coriol= - ((q2(ic,jc,kc)+q2(im,jc,kc))*usrc(jc) +
     %           (q2(ic,jp,kc)+q2(im,jp,kc))*usrc(jp) )*0.25d0*usros
     %          *real(icorio)
c
      dq(ic,jc,kc)=d11q2e-hq1+coriol
      enddo
      enddo
      enddo
c
c     JC = 1   SPECIAL TREATMENT IS NEEDED FOR RADIAL AND VISCOUS 
c     DERIVATIVES AT THE AXIS
c
      jc = 1
      jp = jc + 1
      jmm=jmv(jc)
      jpp=jpv(jc)
cm      do 11 kc=1,n3m
      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
      do ic=1,n1m
      ip=ipv(ic)
      im=imv(ic)
      insy = isym(ic)
      insym = isym(im)
c
c
c    q1 q2 term
c
c             1   d  q_t q_r     q_t q_r
c            --- -----------  +  --------    jc > 2
c             r   d   r            r^2
c
c
      q1nn=(q1(ic,jpp,kc)+q1(ic,jc,kc))
      q1ss=(q1(ic,jc,kc)+q1(ic,jmm,kc))
      h12d=( (q2(ic,jp,kc)+q2(im,jp,kc))*q1nn
     %      -(q2(ic,jc,kc)+q2(im,jc,kc))*q1ss
     %     )*udx2rm(jc)*0.25d0
       q2s1 = (q2(ic,jp,kc) - q2(insy,jp,kc))*0.5d0*usrc(jp)
       q2s2 = (q2(im,jp,kc) - q2(insym,jp,kc))*0.5d0*usrc(jp)
      h12n=  q1(ic,jc,kc)*usrm(jc) * (
     %        ((q2(ic,jp,kc)+q2(im,jp,kc))*usrc(jp)+q2s1 + q2s2)
     %      )*0.25d0
       h12=h12d+h12n
c
c   q1 q3 term
c
c
c                 d  q_t q_x 
c                -----------
c                 d   x      
c
      h13=((q3(ic,jc,kp)+q3(im,jc,kp))*(q1(ic,jc,kpp)+q1(ic,jc,kc))
     %    -(q3(ic,jc,kc)+q3(im,jc,kc))*(q1(ic,jc,kc)+q1(ic,jc,kmm))
     %    )*udx3m(kc)*0.25d0
      hq1=h12+h13
c
c   first derivative of q2 with respect to x1
c
c
c              2      d  q_r / r
c            ------  -----------
c            Re r^2   d   t      
c
      q2e=(q2(ic,jp,kc)*usrc(jp)+q2s1)*0.5d0
      q2w=(q2(im,jp,kc)*usrc(jp)+q2s2)*0.5d0
      d11q2e=(q2e-q2w)*udx1vis1(jc)
c
c
c   coriolis term
c
c
c              1      q_r 
c           - -----  -----
c              Ro      r      
c
      coriol= - ( q2s1        +q2s2 +
     %           (q2(ic,jp,kc)+q2(im,jp,kc))*usrc(jp) )*0.25d0*usros
     %          *real(icorio)
c
      dq(ic,jc,kc)=d11q2e-hq1+coriol
      enddo
      enddo

      return
      end
c
