!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ImplicitAndUpdateQT.F90                        !
!    CONTAINS: subroutine ImplicitAndUpdateQT             !
!                                                         !
!    PURPOSE: Assemble the right-hand side of the         !
!     equation for the azimuthal velocity qt (explicit    !
!     terms, pressure gradient, viscous terms) and call   !
!     the implicit solver. On return qt is the            !
!     provisional velocity                                !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateQT
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,dq,pr,ru1,rhs
      implicit none
      integer :: ic,jc,kc,kp,km,jp,jm,ip,im
      real(dp)    :: h11,udx1,udx1nl,udx1q,dcq1,dpx11
      real(dp)    :: app,acc,amm,d11q1,d22q1,d33q1
      real(dp)    :: alre

      alre=al/ren
!
!  compute the rhs of the factored equation everything at i,j+1/2,k+1/2
!
        do kc=kstart,kend
          km=kmv(kc)
          kp=kpv(kc)
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(jp,jm,ip,im,d11q1,d22q1,d33q1,dcq1,dpx11) &
!$OMP& PRIVATE(h11,udx1,udx1nl,udx1q,app,acc,amm,ic,jc)
          do jc=1,nr
             udx1=dx1*usrm(jc)*al
             udx1nl = dx1*usrm(jc)*0.25d0*al
             udx1q = dx1q*usrm(jc)**2
             app=ap1j(jc)
             acc=ac1j(jc)
             amm=am1j(jc)
             jp=jpv(jc)
             jm=jmv(jc)
             do ic=1,nth
                ip=ipv(ic)
                im=imv(ic)
!
!   11 second deriv. of qt(n)
!
                d11q1=(qt(ip,jc,kc)-qt(ic,jc,kc)*2.d0+qt(im,jc,kc))* &
                   udx1q
!
!   22 second deriv. of qt(n)
!
               d22q1=qt(ic,jp,kc)*app+qt(ic,jc,kc)*acc+qt(ic,jm,kc)*amm
!
!   33 second deriv. of qt(n)
!
               d33q1=qt(ic,jc,kp)*ap3sk(kc) &
                     +qt(ic,jc,kc)*ac3sk(kc) &
                     +qt(ic,jc,km)*am3sk(kc)
!
!   all viscous terms
!
                dcq1 = d11q1 + d22q1 + d33q1
!
!   grad(pr) along 1
!
                dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1
!
!             1   d  q_t q_t
!            --- -----------  azimuthal non-linear term
!             r   d   t
!
      h11=( (qt(ip,jc,kc)+qt(ic,jc,kc))*(qt(ip,jc,kc)+qt(ic,jc,kc)) &
            -(qt(im,jc,kc)+qt(ic,jc,kc))*(qt(im,jc,kc)+qt(ic,jc,kc)) &
           )*udx1nl

!   evaluation of RHS
!
            rhs(ic,jc,kc)=(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc) &
                        +alre*dcq1-dpx11-h11)*dt
!   updating the nonlinear terms
!
                ru1(ic,jc,kc)=dq(ic,jc,kc)
      enddo
      enddo
!$OMP END PARALLEL DO
      enddo
!
      call SolveImpEqnUpdate_QT
      return
      end subroutine ImplicitAndUpdateQT
