!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ImplicitAndUpdateQZ.F90                        !
!    CONTAINS: subroutine ImplicitAndUpdateQZ             !
!                                                         !
!    PURPOSE: Assemble the right-hand side of the         !
!     equation for the axial velocity qz (explicit terms, !
!     pressure gradient, viscous terms) and call the      !
!     implicit solver. On return qz is the provisional    !
!     velocity                                            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateQZ
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qz,dq,qcap, pr,ru3,rhs
      implicit none
      integer :: ic,jc,kc,km,kp,jp,jpp,jmm,ip,ipp,imm
      real(dp)    :: h31,udx1q,udx1,udx3
      real(dp)    :: dq31,dq32,dq33,dcq3,dpx33
      real(dp)    :: aap,aac,aam
      real(dp)    :: alre
      alre=al/ren
!
!  compute the rhs of the factored equation
!  everything at i+1/2,j+1/2,k
!
      do kc=kstart,kend
        if( kc .ge. 2) then
        km=kmv(kc)
        kp=kc+1
        udx3 = al*udx3c(kc)
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(jp,jpp,jmm,ip,ipp,imm,dq31,dq32,dq33,dcq3,dpx33) &
!$OMP& PRIVATE(h31,aap,aac,aam,udx1q,udx1,ic,jc)
        do jc=1,nr
          jmm=jmv(jc)
          jpp=jpv(jc)
          jp=jc+1
          aap=ap3j(jc)
          aam=am3j(jc)
          aac=ac3j(jc)
          udx1=dx1*usrm(jc)*0.25d0*al*0.5d0
          udx1q = dx1q*usrm(jc)**2
          do ic=1,nth
            imm=imv(ic)
            ipp=ipv(ic)
            ip=ipp
!
!   11 second derivatives of qz
!
            dq31=(qz(ipp,jc,kc)-2.d0*qz(ic,jc,kc)+qz(imm,jc,kc))*udx1q
!
!   22 second derivatives of qz
!
            dq32=aam*qz(ic,jmm,kc)+aac*qz(ic,jc,kc)+aap*qz(ic,jpp,kc)
!
!   33 second derivatives of qz
!
            dq33=qz(ic,jc,kp)*ap3ck(kc) &
                 +qz(ic,jc,kc)*ac3ck(kc) &
                 +qz(ic,jc,km)*am3ck(kc)
!
!   viscous terms
!
            dcq3=dq31+dq32+dq33
!
!  component of grad(pr) along x3 direction
!
            dpx33=(pr(ic,jc,kc)-pr(ic,jc,km))*udx3
!
!  right hand side of the momentum equation
!
!            1    d  q_x q_t
!           ---  -----------
!            r    d   t
!
      h31=((dq(ipp,jc,kc)+dq(ipp,jc,km)) &
               *(qz(ipp,jc,kc)+qz(ic,jc,kc)) &
               -(dq(ic,jc,kc)+dq(ic,jc,km)) &
               *(qz(ic,jc,kc)+qz(imm,jc,kc)))*udx1
!
            rhs(ic,jc,kc)=(ga*qcap(ic,jc,kc)+ro*ru3(ic,jc,kc) &
                           +alre*dcq3-dpx33-h31)*dt
!
!  updating of the non-linear terms
!
            ru3(ic,jc,kc)=qcap(ic,jc,kc)
          enddo
          enddo
!$OMP END PARALLEL DO
        endif

      if(kc .eq. 1) then
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc)
        do jc=1,nr
          do ic=1,nth
            rhs(ic,jc, kstart)=0.0d0
          enddo
        enddo
!$OMP END PARALLEL DO
      endif

      enddo

      call SolveImpEqnUpdate_QZ
      return
      end subroutine ImplicitAndUpdateQZ
