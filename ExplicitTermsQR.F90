!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ExplicitTermsQR.F90                            !
!    CONTAINS: subroutine ExplicitTermsQR                 !
!                                                         !
!    PURPOSE: Compute the explicit terms of the equation  !
!     for qr = r*v_r: the non-linear terms except d(qt    !
!     qr)/dtheta, the cross-derivative viscous term and   !
!     the Coriolis force. Result in dph                   !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsQR
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,dph
      implicit none
      integer :: ic,jc,kc,kp,jp,jm
      integer :: ipp,imm,kmm,kpp,insy
      real(dp)    :: h22,hq2,h23,h11n
      real(dp)    :: q1e,q1w,q2s1, d11q2e
      real(dp)    :: coriol
!
!     h term for the qr momentum equation at i+1/2,j,k+1/2
!
      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(jc,jp,jm,ic,ipp,imm) &
!$OMP& PRIVATE(h22,h11n,h23,hq2,q1e,q1w,d11q2e,coriol)
      do jc=3,nr
      jm=jc-1
      jp=jc+1
      do ic=1,nth
      imm=imv(ic)
      ipp=ipv(ic)
!
!     qr qr term
!
!                 d  q_r q_r / r
!                ---------------
!                 d   r
!
      h22=( (qr(ic,jp,kc)*usrc(jp)+qr(ic,jc,kc)*usrc(jc)) &
            *(qr(ic,jp,kc)+qr(ic,jc,kc)) &
            -(qr(ic,jc,kc)*usrc(jc)+qr(ic,jm,kc)*usrc(jm)) &
            *(qr(ic,jc,kc)+qr(ic,jm,kc)) &
           )*udx2c(jc)*0.25d0
!
!   qt qt term  not differentiated
!
!             ( q_t )^2
!
      h11n=((qt(ipp,jc,kc)+qt(ipp,jm,kc) &
              +qt(ic,jc,kc)+qt(ic,jm,kc))*0.25d0)**2
!
!     qr qz term
!
!                 d  q_x q_r
!                -----------
!                 d   x
!
      h23=((qz(ic,jc,kp)+qz(ic,jm,kp))*(qr(ic,jc,kpp)+qr(ic,jc,kc)) &
           -(qz(ic,jc,kc)+qz(ic,jm,kc))*(qr(ic,jc,kc)+qr(ic,jc,kmm)) &
           )*udx3m(kc)*0.25d0
!
      hq2=h22+h23-h11n
!
!   second derivative of qt with respect to x1
!
!              2      d  q_t
!          - ------  --------
!            Re r     d   t
!
      q1e=(qt(ipp,jc,kc)+qt(ipp,jm,kc))
      q1w=(qt(ic,jc,kc)+qt(ic,jm,kc))
      d11q2e=-(q1e-q1w)*udx1vis2(jc)
!
!   coriolis term
!
!              1
!             -----   r q_t
!              Ro
!
      coriol=(qt(ic,jc,kc)+qt(ipp,jc,kc)+qt(ic,jm,kc)+ &
               qt(ipp,jm,kc))*0.25d0*rc(jc)*usros
!
      dph(ic,jc,kc)=d11q2e-hq2+coriol
!
      enddo
      enddo
!$OMP END PARALLEL DO
      enddo

!     JC = 2   SPECIAL TREATMENT IS NEEDED FOR RADIAL
!     DERIVATIVE AT THE AXIS
!
      jc=2
      jm=jc-1
      jp=jc+1
      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,ipp,imm,insy) &
!$OMP& PRIVATE(q2s1,h22,h11n,h23,hq2,q1e,q1w,d11q2e,coriol)
       do ic=1,nth
      imm=imv(ic)
      ipp=ipv(ic)
      insy = isym(ic)
!
!     qr qr term
!
!                 d  q_r q_r / r
!                ---------------
!                 d   r
!
       q2s1 = (qr(ic,jc,kc) - qr(insy,jc,kc))*0.5d0*usrc(jc)
      h22=( (qr(ic,jp,kc)*usrc(jp)+qr(ic,jc,kc)*usrc(jc)) &
            *(qr(ic,jp,kc)+qr(ic,jc,kc)) &
            -(qr(ic,jc,kc)*usrc(jc)+q2s1 ) &
            *(qr(ic,jc,kc)             ) &
           )*udx2c(jc)*0.25d0
!
!   qt qt term  not differentiated
!
!             ( q_t )^2
!
      h11n=((qt(ipp,jc,kc)+qt(ipp,jm,kc) &
              +qt(ic,jc,kc)+qt(ic,jm,kc))*0.25d0)**2
!
!     qr qz term
!
!                 d  q_x q_r
!                -----------
!                 d   x
!
      h23=((qz(ic,jc,kp)+qz(ic,jm,kp))*(qr(ic,jc,kpp)+qr(ic,jc,kc)) &
           -(qz(ic,jc,kc)+qz(ic,jm,kc))*(qr(ic,jc,kc)+qr(ic,jc,kmm)) &
           )*udx3m(kc)*0.25d0
!
      hq2=h22+h23-h11n
!
!   second derivative of qt with respect to x1
!
!              2      d  q_t
!          - ------  --------
!            Re r     d   t
!
      q1e=(qt(ipp,jc,kc)+qt(ipp,jm,kc))
      q1w=(qt(ic,jc,kc)+qt(ic,jm,kc))
      d11q2e=-(q1e-q1w)*udx1vis2(jc)
!
!   coriolis term
!
!              1
!             -----   r q_t
!              Ro
!
      coriol=(qt(ic,jc,kc)+qt(ipp,jc,kc)+qt(ic,jm,kc)+ &
               qt(ipp,jm,kc))*0.25d0*rc(jc)*usros
!
      dph(ic,jc,kc)=d11q2e-hq2+coriol
!
      enddo
!$OMP END PARALLEL DO
      enddo

      return
      end subroutine ExplicitTermsQR
