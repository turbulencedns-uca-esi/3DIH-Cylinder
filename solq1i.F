************************************************************************
c
c   this subroutine performs the inversion of the q1 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q1
c   are treated implicitly
c         direction x1
c
      subroutine solq1i
      use param
      use tridiag
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,rhs
      implicit none
      integer :: im,ip,ic,jc,kc
      real    :: ugmmm,ugm2
      real    :: betadx, betanl

      real amil(m1),acil(m1),apil(m1),fil(m1)
      real amiT(m1m-1), apiT(m1m-1), aciT(m1m)
      real appi(m1m-2), u(m1m), gamma, fact
      integer ipiv(m1), info1, info2

      betadx=beta*dx1q*al
      betanl=dt*dx1*al*0.25

      do kc=kstart,kend

!$OMP  PARALLEL DO
!$OMP$ DEFAULT(none)
!$OMP$ SHARED(n2m,n1m,betadx,betanl,rhs,usrm,q1,imv,ipv,kc)
!$OMP$ PRIVATE(ugmmm,ugm2,im,ip,ic,jc)
!$OMP$ PRIVATE(amil,apil,acil,fil,fact,u,gamma)
!$OMP$ PRIVATE(aciT,amiT,apiT,appi,ipiv,info1,info2)
       do jc=1,n2m
        ugmmm=betadx*usrm(jc)**2
        ugm2=betanl*usrm(jc)
         do ic=1,n1m
            im = imv(ic)
            ip = ipv(ic)
            apil(ic)=  -ugmmm   +ugm2*(q1(ip,jc,kc)+q1(ic,jc,kc))
            amil(ic)=  -ugmmm   -ugm2*(q1(im,jc,kc)+q1(ic,jc,kc))
            acil(ic)=1.+ugmmm*2.+ugm2*(q1(ip,jc,kc)-q1(im,jc,kc))
            fil(ic) = rhs(ic,jc,kc)
         end do

c     Solves for a vector rrr(1:n1f) the “cyclic” set of linear equations
c     inline of function tripvmy

c     Choose a pivot as -b(1)
         gamma=-acil(1)

c     Set up the diagonal of the modified tridiagonal system.
c     alpha = api(n1f), beta = ami(1)

         aciT(1)=acil(1)-gamma
         aciT(2:(n1m-1)) = acil(2:(n1m-1))
         aciT(n1m)=acil(n1m)-apil(n1m)*amil(1)/gamma
   
         amiT=amil(2:n1m)
         apiT=apil(1:(n1m-1))

c      Solve A · x = r.
c      Factorize matrix

         call dgttrf(n1m, amiT, aciT, apiT, appi, ipiv, info1)
         call dgttrs('N', n1m, 1, amiT, aciT, apiT, appi, ipiv, fil,
     %               n1m, info1)


c      Set up the vector u.
          u(1)=gamma
          do ic=2,n1m-1
           u(ic) = 0.0
          enddo
          u(n1m)=apil(n1m)

c      Solve A · z = u.

          call dgttrs('n', n1m, 1, amiT, aciT, apiT, appi, ipiv, u,
     %       n1m, info2)

c      Form v · x/(1 + v · z).

          fact=(fil(1)+amil(1)*fil(n1m)/gamma)/
     %         (1.+u(1)+u(n1m)*amil(1)/gamma)

c      Now get the solution vector x.
           do ic=1,n1m
             rhs(ic,jc,kc) = fil(ic)-fact*u(ic)
           end do
        end do
!$OMP  END PARALLEL DO
       end do
      return
      end
