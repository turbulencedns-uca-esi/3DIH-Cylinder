c************************************************************************
c
c   this subroutine performs the inversion of the q1 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q1
c   are treated implicitly
c
      subroutine solq1j
      use param
      use tridiag
      use mpi_param, only: kstart,kend
      use local_arrays, only : rhs
      implicit none
      integer :: ic,jc,kc

      real amjl(m2m),apjl(m2m),acjl(m2m),fjl(m2m)
      real amjT(m2m-1),apjT(m2m-1),acjT(m2m), appj(m2m-2)
      real betadx
      integer info,jpiv(m2m)

      betadx=beta*al

      do jc=1,n2m
        apjl(jc)= -ap1j(jc)*betadx
        acjl(jc)=1.d0-ac1j(jc)*betadx
        amjl(jc)= -am1j(jc)*betadx
      end do

      amjT=amjl(2:n2m)
      apjT=apjl(1:(n2m-1))
      acjT=acjl

      call dgttrf(n2m, amjT, acjT, apjT, appj, jpiv, info)


      do kc=kstart,kend

!$OMP  PARALLEL DO
!$OMP$ DEFAULT(none)
!$OMP$ PRIVATE(fjl,ic,jc,info)
!$OMP$ SHARED(kc,acjT,amjT,apjT,appj)
!$OMP$ SHARED(n2m,n1m,rhs,jpiv)
       do ic=1,n1m
        do jc=1,n2m
         fjl(jc)=rhs(ic,jc,kc)
        end do

         call dgttrs('N', n2m, 1, amjT, acjT, apjT, appj, jpiv, fjl,
     %               n2m, info)

         do jc=1,n2m
          rhs(ic,jc,kc) = fjl(jc)
         end do
        end do 
!$OMP  END PARALLEL DO
      end do

      return
      end
