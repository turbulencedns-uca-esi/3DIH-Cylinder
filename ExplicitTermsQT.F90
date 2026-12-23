!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ExplicitTermsQT.F90                            !
!    CONTAINS: subroutine ExplicitTermsQT                 !
!                                                         !
!    PURPOSE: Compute the explicit terms of the equation  !
!     for the azimuthal velocity qt: the non-linear terms !
!     except d(qt qt)/dtheta (treated implicitly in       !
!     SolveImpEqnUpdate_QT), the cross-derivative viscous !
!     term and the Coriolis force. Result in dq           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsQT
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,dq
      implicit none
      integer :: ic,jc,kc,jp,jm,ip,im
      integer :: kmm,kpp,kp,jmm,jpp,insy,insym
      real(dp)    :: h12d,h12n,h13,h12,hq1
      real(dp)    :: q1nn,q1ss,q2e,q2w,d11q2e
      real(dp)    :: coriol,q2s1,q2s2
!
!     h term for the qt momentum equation at i,j+1/2,k+1/2
!
      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
      do jc=2,nr
      jmm=jmv(jc)
      jpp=jpv(jc)
      jp=jc+1
      jm=jc-1
      do ic=1,nth
      ip=ipv(ic)
      im=imv(ic)
!
!    qt qr term
!
!             1   d  q_t q_r     q_t q_r
!            --- -----------  +  --------    jc > 2
!             r   d   r            r^2
!
      q1nn=(qt(ic,jpp,kc)+qt(ic,jc,kc))
      q1ss=(qt(ic,jc,kc)+qt(ic,jmm,kc))
      h12d=( (qr(ic,jp,kc)+qr(im,jp,kc))*q1nn &
             -(qr(ic,jc,kc)+qr(im,jc,kc))*q1ss &
            )*udx2rm(jc)*0.25d0
      h12n=  qt(ic,jc,kc)*usrm(jc) * ( &
                         (qr(ic,jp,kc)+qr(im,jp,kc))*usrc(jp) &
                        +(qr(ic,jc,kc)+qr(im,jc,kc))*usrc(jc) )*0.25d0
       h12=h12d+h12n
!
!   qt qz term
!
!                 d  q_t q_x
!                -----------
!                 d   x
!
      h13=((qz(ic,jc,kp)+qz(im,jc,kp))*(qt(ic,jc,kpp)+qt(ic,jc,kc)) &
           -(qz(ic,jc,kc)+qz(im,jc,kc))*(qt(ic,jc,kc)+qt(ic,jc,kmm)) &
           )*udx3m(kc)*0.25d0
      hq1=h12+h13
!
!   first derivative of qr with respect to x1
!
!              2      d  q_r / r
!            ------  -----------
!            Re r^2   d   t
!
      q2e=(qr(ic,jp,kc)*usrc(jp)+qr(ic,jc,kc)*usrc(jc))*0.5d0
      q2w=(qr(im,jp,kc)*usrc(jp)+qr(im,jc,kc)*usrc(jc))*0.5d0
      d11q2e=(q2e-q2w)*udx1vis1(jc)
!
!   coriolis term
!
!              1      q_r
!           - -----  -----
!              Ro      r
!
      coriol= - ((qr(ic,jc,kc)+qr(im,jc,kc))*usrc(jc) + &
                  (qr(ic,jp,kc)+qr(im,jp,kc))*usrc(jp) )*0.25d0*usros
!
      dq(ic,jc,kc)=d11q2e-hq1+coriol
      enddo
      enddo
      enddo
!
!     JC = 1   SPECIAL TREATMENT IS NEEDED FOR RADIAL AND VISCOUS
!     DERIVATIVES AT THE AXIS
!
      jc = 1
      jp = jc + 1
      jmm=jmv(jc)
      jpp=jpv(jc)
      do kc=kstart,kend
      kmm=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
      do ic=1,nth
      ip=ipv(ic)
      im=imv(ic)
      insy = isym(ic)
      insym = isym(im)
!
!    qt qr term
!
!             1   d  q_t q_r     q_t q_r
!            --- -----------  +  --------    jc > 2
!             r   d   r            r^2
!
      q1nn=(qt(ic,jpp,kc)+qt(ic,jc,kc))
      q1ss=(qt(ic,jc,kc)+qt(ic,jmm,kc))
      h12d=( (qr(ic,jp,kc)+qr(im,jp,kc))*q1nn &
             -(qr(ic,jc,kc)+qr(im,jc,kc))*q1ss &
            )*udx2rm(jc)*0.25d0
       q2s1 = (qr(ic,jp,kc) - qr(insy,jp,kc))*0.5d0*usrc(jp)
       q2s2 = (qr(im,jp,kc) - qr(insym,jp,kc))*0.5d0*usrc(jp)
      h12n=  qt(ic,jc,kc)*usrm(jc) * ( &
               ((qr(ic,jp,kc)+qr(im,jp,kc))*usrc(jp)+q2s1 + q2s2) &
             )*0.25d0
       h12=h12d+h12n
!
!   qt qz term
!
!                 d  q_t q_x
!                -----------
!                 d   x
!
      h13=((qz(ic,jc,kp)+qz(im,jc,kp))*(qt(ic,jc,kpp)+qt(ic,jc,kc)) &
           -(qz(ic,jc,kc)+qz(im,jc,kc))*(qt(ic,jc,kc)+qt(ic,jc,kmm)) &
           )*udx3m(kc)*0.25d0
      hq1=h12+h13
!
!   first derivative of qr with respect to x1
!
!              2      d  q_r / r
!            ------  -----------
!            Re r^2   d   t
!
      q2e=(qr(ic,jp,kc)*usrc(jp)+q2s1)*0.5d0
      q2w=(qr(im,jp,kc)*usrc(jp)+q2s2)*0.5d0
      d11q2e=(q2e-q2w)*udx1vis1(jc)
!
!   coriolis term
!
!              1      q_r
!           - -----  -----
!              Ro      r
!
      coriol= - ( q2s1        +q2s2 + &
                  (qr(ic,jp,kc)+qr(im,jp,kc))*usrc(jp) )*0.25d0*usros
!
      dq(ic,jc,kc)=d11q2e-hq1+coriol
      enddo
      enddo

      return
      end subroutine ExplicitTermsQT
