!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ExplicitTermsTemp.F90                          !
!    CONTAINS: subroutine ExplicitTermsTemp               !
!                                                         !
!    PURPOSE: Compute the explicit terms of the           !
!     temperature equation: the convective terms except   !
!     d(qt T)/dtheta, and the uniform internal heating    !
!     1/sqrt(Ra Pr). Result in hro                        !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsTemp
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qr,qz,hro,temp
      implicit none
      integer :: ic,jc,kc
      integer :: kpp,km,kp,jp,jmm,jpp,ipp,imm
      real(dp)    :: h32,h33
!
!     h term for the temperature equation at i+1/2,j+1/2,k+1/2
!
      do kc=kstart,kend
      km=kmv(kc)
      kpp=kpv(kc)
      kp=kc+1
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(jc,jp,jmm,jpp,ic,ipp,imm,h32,h33)
      do jc=1,nr
      jp=jc+1
      jmm=jmv(jc)
      jpp=jpv(jc)
      do ic=1,nth
      imm=imv(ic)
      ipp=ipv(ic)
!
!    rho qr term
!
!            1    d  rho q_r
!           ---  -----------
!            r    d   r
!
      h32=(qr(ic,jp,kc)*(temp(ic,jpp,kc)+temp(ic,jc,kc))- &
            qr(ic,jc,kc)*(temp(ic,jc,kc)+temp(ic,jmm,kc)) &
           )*udx2rm(jc)*0.5d0
!
!    rho qz term
!
!                 d  rho q_x
!                -----------
!                 d   x
!
      h33=(qz(ic,jc,kp)*(temp(ic,jc,kpp)+temp(ic,jc,kc))- &
            qz(ic,jc,kc)*(temp(ic,jc,kc)+temp(ic,jc,km)) &
           )*udx3m(kc)*0.5d0
!
      hro(ic,jc,kc)=-(h32+h33)+1.0d0/pec
!
      enddo
      enddo
!$OMP END PARALLEL DO
      enddo

      return
      end subroutine ExplicitTermsTemp
