************************************************************************
c   this subroutine performs the inversion of the q3 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q3
c   are treated implicitly
c       direction x1
c
      subroutine solq3i
      use param
      use tridiag
      use mpi_param, only: kstart,kend
      use local_arrays, only : q1,rhs
      implicit none
      integer :: im,ip,km,ic,jc,kc
      real :: ugmmm,ugm2
      real :: betadx, betanl

      real amil(m1),acil(m1),apil(m1),fil(m1)
      real amiT(m1m-1), apiT(m1m-1), aciT(m1m)
      real appi(m1m-2), u(m1m), gamma, fact
      integer ipiv(m1), info1, info2
      
      betadx=beta*al
      betanl=dt*dx1*al*0.5d0*0.25d0

      do kc= kstart,kend
        km = kmv(kc)
!$OMP  PARALLEL DO
!$OMP$ DEFAULT(none)
!$OMP$ SHARED(n2m,n1m,betadx,betanl,rhs,usrm,q1,imv,ipv,kc,km)
!$OMP$ SHARED(udx1qm)
!$OMP$ PRIVATE(ugmmm,ugm2,im,ip,ic,jc)
!$OMP$ PRIVATE(amil,apil,acil,fil,fact,u,gamma)
!$OMP$ PRIVATE(aciT,amiT,apiT,appi,ipiv,info1,info2)
        do jc=1,n2m
          ugm2=betanl*usrm(jc)
          ugmmm=betadx*udx1qm(jc)
          do ic=1,n1m
            im = imv(ic)
            ip = ipv(ic)
            apil(ic)=-ugmmm+ugm2*(q1(ip,jc,kc)+q1(ip,jc,km))
            amil(ic)=-ugmmm-ugm2*(q1(ic,jc,kc)+q1(ic,jc,km))
            acil(ic)=1.d0+ugmmm*2.d0+ugm2*(q1(ip,jc,kc)+q1(ip,jc,km)-
     %                q1(ic,jc,kc)-q1(ic,jc,km))
            
cm====================================================            
            fil(ic)=rhs(ic,jc,kc)
cm=====================================================            
          end do

         gamma=-acil(1)

         aciT(1)=acil(1)-gamma
         aciT(2:(n1m-1)) = acil(2:(n1m-1))
         aciT(n1m)=acil(n1m)-apil(n1m)*amil(1)/gamma
   
         amiT=amil(2:n1m)
         apiT=apil(1:(n1m-1))

         call dgttrf(n1m, amiT, aciT, apiT, appi, ipiv, info1)
         call dgttrs('N', n1m, 1, amiT, aciT, apiT, appi, ipiv, fil,
     %               n1m, info1)

          u(1)=gamma
          do ic=2,n1m-1
           u(ic) = 0.0
          enddo
          u(n1m)=apil(n1m)

          call dgttrs('n', n1m, 1, amiT, aciT, apiT, appi, ipiv, u,
     %       n1m, info2)


          fact=(fil(1)+amil(1)*fil(n1m)/gamma)/
     %         (1.+u(1)+u(n1m)*amil(1)/gamma)

           do ic=1,n1m
             rhs(ic,jc,kc) = fil(ic)-fact*u(ic)
           end do
        end do
!$OMP  END PARALLEL DO
       end do
      return
      end
