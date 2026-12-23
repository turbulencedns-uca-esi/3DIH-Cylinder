!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ExplicitTermsQZ.F90                            !
!    CONTAINS: subroutine ExplicitTermsQZ                 !
!                                                         !
!    PURPOSE: Compute the explicit terms of the equation  !
!     for the axial velocity qz: the non-linear terms     !
!     except d(qt qz)/dtheta, and the buoyancy. Result in !
!     qcap                                                !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsQZ
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,qcap,temp
      implicit none
      integer :: ic,jc,kc
      integer :: km,kp,jp,jmm,jpp,ipp,imm
      real(dp)    :: h32,h33
      real(dp)    :: densit
!
!     h term for the qz momentum equation at i+1/2,j+1/2,k
!
      do kc=kstart,kend
        if(kc .ge. 2) then
      km=kmv(kc)
      kp=kc+1
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(jc,jp,jmm,jpp,ic,ipp,imm,h32,h33,densit)
      do jc=1,nr
      jp=jc+1
      jmm=jmv(jc)
      jpp=jpv(jc)
      do ic=1,nth
      imm=imv(ic)
      ipp=ipv(ic)
!
!    qz qr term
!
!            1    d  q_x q_r
!           ---  -----------
!            r    d   r
!
      h32=(((qr(ic,jp,kc)+qr(ic,jp,km)) &
            *(qz(ic,jpp,kc)+qz(ic,jc,kc))) &
           -((qr(ic,jc,kc)+qr(ic,jc,km)) &
            *(qz(ic,jc,kc)+qz(ic,jmm,kc))))*udx2rm(jc)*0.25d0
!
!    qz qz term
!
!                 d  q_x q_x
!                -----------
!                 d   x
!
      h33=((qz(ic,jc,kp)+qz(ic,jc,kc))*(qz(ic,jc,kp)+qz(ic,jc,kc)) &
           -(qz(ic,jc,kc)+qz(ic,jc,km))*(qz(ic,jc,kc)+qz(ic,jc,km)) &
           )*udx3c(kc)*0.25d0
!
!  add the buoyancy term
!
            densit=(temp(ic,jc,kc)+temp(ic,jc,km))*0.5d0*real(ibuo,dp)
!
      qcap(ic,jc,kc)=-(h32+h33)+densit
      enddo
      enddo
!$OMP END PARALLEL DO
        endif
      enddo

      return
      end subroutine ExplicitTermsQZ
