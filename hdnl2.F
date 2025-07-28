
c***********************************************************************
      subroutine hdnl2
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3,dph
      implicit none
      integer :: ic,jc,kc,kp,jp,jm
      integer :: ipp,imm,kmm,kpp,insy
      real    :: h22,hq2,h23,h11n 
      real    :: q1e,q1w,q2s1, d11q2e
      real    :: coriol
c
c     h term for the q2 momentum equation at i+1/2,j,k+1/2
c
cm      do 20 kc=1,n3m
      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(jc,jp,jm,ic,ipp,imm)
!$OMP$ PRIVATE(h22,h11n,h23,hq2,q1e,q1w,d11q2e,coriol)
      do jc=3,n2m
      jm=jc-1
      jp=jc+1
      do ic=1,n1m
      imm=imv(ic)
      ipp=ipv(ic)
c
c     q2 q2 term
c
c
c                 d  q_r q_r / r
c                ---------------
c                 d   r      
c
      h22=( (q2(ic,jp,kc)*usrc(jp)+q2(ic,jc,kc)*usrc(jc))
     %     *(q2(ic,jp,kc)+q2(ic,jc,kc))
     %     -(q2(ic,jc,kc)*usrc(jc)+q2(ic,jm,kc)*usrc(jm))
     %     *(q2(ic,jc,kc)+q2(ic,jm,kc))
     %    )*udx2c(jc)*0.25d0
c
c   q1 q1 term  not differentiated
c
c             ( q_t )^2
c
      h11n=((q1(ipp,jc,kc)+q1(ipp,jm,kc)
     %       +q1(ic,jc,kc)+q1(ic,jm,kc))*0.25d0)**2
c
c     q2 q3 term
c
c
c                 d  q_x q_r 
c                -----------
c                 d   x      
c
      h23=((q3(ic,jc,kp)+q3(ic,jm,kp))*(q2(ic,jc,kpp)+q2(ic,jc,kc))
     %    -(q3(ic,jc,kc)+q3(ic,jm,kc))*(q2(ic,jc,kc)+q2(ic,jc,kmm))
     %    )*udx3m(kc)*0.25d0
c
      hq2=h22+h23-h11n
c
c   second derivative of q1 with respect to x1
c
c
c              2      d  q_t    
c          - ------  --------
c            Re r     d   t      
c
      q1e=(q1(ipp,jc,kc)+q1(ipp,jm,kc))
      q1w=(q1(ic,jc,kc)+q1(ic,jm,kc))
      d11q2e=-(q1e-q1w)*udx1vis2(jc)
c
c
c   coriolis term
c
c
c              1            
c             -----   r q_t
c              Ro             
c
      coriol=(q1(ic,jc,kc)+q1(ipp,jc,kc)+q1(ic,jm,kc)+
     %        q1(ipp,jm,kc))*0.25d0*rc(jc)*usros*real(icorio)
c
      dph(ic,jc,kc)=d11q2e-hq2+coriol
c
!$OMP  END PARALLEL DO
      enddo
      enddo
      enddo

c
c     JC = 2   SPECIAL TREATMENT IS NEEDED FOR RADIAL 
c     DERIVATIVE AT THE AXIS
c
      jc=2
      jm=jc-1
      jp=jc+1
cm      do 21 kc=1,n3m
      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,ipp,imm,insy)      
!$OMP$ PRIVATE(q2s1,h22,h11n,h23,hq2,q1e,q1w,d11q2e,coriol)      
       do ic=1,n1m
      imm=imv(ic)
      ipp=ipv(ic)
      insy = isym(ic)
c
c     q2 q2 term
c
c
c                 d  q_r q_r / r
c                ---------------
c                 d   r      
c
       q2s1 = (q2(ic,jc,kc) - q2(insy,jc,kc))*0.5d0*usrc(jc)
      h22=( (q2(ic,jp,kc)*usrc(jp)+q2(ic,jc,kc)*usrc(jc))
     %     *(q2(ic,jp,kc)+q2(ic,jc,kc))
     %     -(q2(ic,jc,kc)*usrc(jc)+q2s1 )
     %     *(q2(ic,jc,kc)             )
     %    )*udx2c(jc)*0.25d0
c
c   q1 q1 term  not differentiated
c
c             ( q_t )^2
c
      h11n=((q1(ipp,jc,kc)+q1(ipp,jm,kc)
     %       +q1(ic,jc,kc)+q1(ic,jm,kc))*0.25d0)**2
c
c     q2 q3 term
c
c
c                 d  q_x q_r 
c                -----------
c                 d   x      
c
      h23=((q3(ic,jc,kp)+q3(ic,jm,kp))*(q2(ic,jc,kpp)+q2(ic,jc,kc))
     %    -(q3(ic,jc,kc)+q3(ic,jm,kc))*(q2(ic,jc,kc)+q2(ic,jc,kmm))
     %    )*udx3m(kc)*0.25d0
c
      hq2=h22+h23-h11n
c
c   second derivative of q1 with respect to x1
c
c
c              2      d  q_t    
c          - ------  --------
c            Re r     d   t      
c
      q1e=(q1(ipp,jc,kc)+q1(ipp,jm,kc))
      q1w=(q1(ic,jc,kc)+q1(ic,jm,kc))
      d11q2e=-(q1e-q1w)*udx1vis2(jc)
c
c
c   coriolis term
c
c
c              1            
c             -----   r q_t
c              Ro             
c
      coriol=(q1(ic,jc,kc)+q1(ipp,jc,kc)+q1(ic,jm,kc)+
     %        q1(ipp,jm,kc))*0.25d0*rc(jc)*usros*real(icorio)
c
      dph(ic,jc,kc)=d11q2e-hq2+coriol
c
      enddo
!$OMP END PARALLEL DO
      enddo
      
      return
      end
c
