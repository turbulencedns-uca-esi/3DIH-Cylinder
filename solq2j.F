
***********************************************************************
c************************************************************************
c   this subroutine performs the inversion of the q2 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q2
c   are treated implicitly
c   in the first part the rhs is calculated
c         direction x2
c
      subroutine solq2j
      use param
      use tridiag
      use mpi_param, only: kstart,kend
      use local_arrays, only : rhs
      implicit none
      real, dimension(m2):: amjl,apjl,acjl,fjl
      integer :: ic,jc,kc

      real amjT(m2m),apjT(m2m),acjT(m2), appj(m2-2)
      real betadx
      integer info,jpiv(m2m)

      betadx=beta*al

      amjl(1)=0.
      apjl(1)=0.
      acjl(1)=1.
      amjl(n2)=0.
      apjl(n2)=0.
      acjl(n2)=1.

      do jc=2,n2m
       apjl(jc)=-ap2j(jc)*betadx
       acjl(jc)=1.-ac2j(jc)*betadx
       amjl(jc)=-am2j(jc)*betadx
      end do

      amjT=amjl(2:n2)
      apjT=apjl(1:(n2-1))
      acjT=acjl

      call dgttrf(n2, amjT, acjT, apjT, appj, jpiv, info)

      do kc= kstart,kend

!$OMP  PARALLEL DO
!$OMP$ DEFAULT(none)
!$OMP$ SHARED(kc)
!$OMP$ SHARED(amjT,acjT,apjT,appj,jpiv)
!$OMP$ SHARED(n2m,n1m,rhs,n2)
!$OMP$ PRIVATE(jc,ic,info,fjl)
        do ic=1,n1m
          fjl(1)=0.d0
          do jc=2,n2m
            fjl(jc)=rhs(ic,jc,kc)
          end do
          fjl(n2)=0.d0
          
         call dgttrs('N', n2, 1, amjT, acjT, apjT, appj, jpiv, fjl,
     %               n2, info)
          do jc=1,n2
            rhs(ic,jc,kc) = fjl(jc)  
          end do
           
        end do
!$OMP  END PARALLEL DO

      end do 
      return
      end
