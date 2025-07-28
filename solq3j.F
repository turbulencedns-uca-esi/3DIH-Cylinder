
c
c
************************************************************************
c   this subroutine performs the inversion of the q3 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q3
c   are treated implicitly
c       direction x2
c
      subroutine solq3j
      use param
      use tridiag
      use mpi_param, only: kstart,kend
      use local_arrays, only : rhs
      implicit none
      real, dimension(m2m):: amjl,apjl,acjl,fjl
      integer :: ic,jc,kc

      real amjT(m2m-1),apjT(m2m-1),acjT(m2m), appj(m2m-2)
      real betadx
      integer info,jpiv(m2m)

      betadx=beta*al

      do jc=1,n2m
        apjl(jc)=-ap3j(jc)*betadx
        amjl(jc)=-am3j(jc)*betadx
        acjl(jc)=1.-ac3j(jc)*betadx
      end do

      amjT=amjl(2:n2m)
      apjT=apjl(1:(n2m-1))
      acjT=acjl

      call dgttrf(n2m, amjT, acjT, apjT, appj, jpiv, info)

cm      do kc=1,n3m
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
c
      return
      end
