!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ImplicitAndUpdateQR.F90                        !
!    CONTAINS: subroutine ImplicitAndUpdateQR             !
!                                                         !
!    PURPOSE: Assemble the right-hand side of the         !
!     equation for qr = r*v_r (explicit terms, pressure   !
!     gradient, viscous terms) and call the implicit      !
!     solver. On return qr is the provisional velocity    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateQR
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qr,pr,dq,rhs,dph,ru2
      implicit none
      integer :: ic,jc,kc,km,kp,jp,jm,ip,im,insy
      real(dp)    :: h21,udx1,udx2,udx1q
      real(dp)    :: d11q2,d33q2,dcq2,dpx22,q2s1
      real(dp)    :: d22q2
      real(dp)    :: aap,aac,aam
      real(dp)    :: alre

      alre=al/ren
!
!  compute the rhs of the factored equation
!  everything at i+1/2,j,k+1/2
!
!    points inside the flowfield
!
        do kc= kstart,kend
          km=kmv(kc)
          kp=kpv(kc)
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(h21,udx1,udx2,udx1q,d11q2,d33q2,dcq2,dpx22) &
!$OMP& PRIVATE(jp,jm,ip,im,ic,jc)
          do jc=2,nr
            jm=jc-1
            jp=jc+1
            udx1q =  dx1q*usrc(jc)**2
            udx2 = rc(jc)*al*udx2c(jc)
            udx1 = dx1*0.25d0*usrc(jc)*al*0.5d0
             do ic=1,nth
               im=imv(ic)
               ip=ipv(ic)
!
!   11 second derivative of qr
!
            d11q2=(qr(ip,jc,kc)-2.d0*qr(ic,jc,kc)+qr(im,jc,kc))* &
                   udx1q
!
!   33 second derivative of qr
!
               d33q2=qr(ic,jc,kp)*ap3sk(kc) &
                     +qr(ic,jc,kc)*ac3sk(kc) &
                     +qr(ic,jc,km)*am3sk(kc)
!
            dcq2 = d11q2 + d33q2
!
!   component of grad(pr) along 2 direction
!
            dpx22=(pr(ic,jc,kc)-pr(ic,jm,kc))*udx2
!
!             1   d  q_t q_r
!            --- -----------
!             r   d   t
!
      h21=((dq(ip,jc,kc)+dq(ip,jm,kc)) &
            *(qr(ip,jc,kc)+qr(ic,jc,kc)) &
            -(dq(ic,jc,kc)+dq(ic,jm,kc)) &
            *(qr(ic,jc,kc)+qr(im,jc,kc)))*udx1
!
            rhs(ic,jc,kc)=(ga*dph(ic,jc,kc)+ro*ru2(ic,jc,kc) &
                           +alre*dcq2-dpx22-h21)*dt

            ru2(ic,jc,kc)=dph(ic,jc,kc)
      enddo
      enddo
!$OMP END PARALLEL DO
      enddo

!   22 second derivative of qr
!
!     jc = 2 (axis of symmetry)
!
         jc = 2
         jp = jc + 1
         jm = jc - 1
         do kc=kstart,kend
         km=kmv(kc)
         kp=kpv(kc)
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(ic,insy,q2s1,d22q2)
         do ic=1,nth
            insy = isym(ic)
            q2s1 = (qr(ic,jc,kc) - qr(insy,jc,kc))*0.5d0*usrc(jc)

            d22q2=( &
              (qr(ic,jp,kc)*usrc(jp)-qr(ic,jc,kc)*usrc(jc))*rmsg2rm(jc) &
             -(qr(ic,jc,kc)*usrc(jc)-q2s1             )*rmsg2rm(jm) &
                        )/g2rc(jc) *dx2q &
              -qr(ic,jc,kc)*usrc(jc)**2
!
               rhs(ic,jc,kc)=rhs(ic,jc,kc) +alre*d22q2*dt

         end do
!$OMP END PARALLEL DO
      end do
!
!     inner points
!
         do kc=kstart,kend
         km=kmv(kc)
         kp=kpv(kc)
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc,jp,jm,aap,aac,aam,d22q2)
         do jc=3,nr
            jm=jc-1
            jp=jc+1
            aap=ap2je(jc)
            aac=ac2je(jc)
            aam=am2je(jc)
            do ic=1,nth
               d22q2=qr(ic,jp,kc)*aap+qr(ic,jc,kc)*aac+qr(ic,jm,kc)*aam
!
               rhs(ic,jc,kc)=rhs(ic,jc,kc) +alre*d22q2*dt
            end do
         end do
!$OMP END PARALLEL DO
      end do

      do kc=kstart,kend
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic)
        do ic=1,nth
         rhs(ic,1,kc)=0.d0
         rhs(ic,n2,kc)=0.d0

        end do
!$OMP END PARALLEL DO
      end do

      call SolveImpEqnUpdate_QR



      return
      end subroutine ImplicitAndUpdateQR
