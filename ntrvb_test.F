
c************************************************************************
c  ****************************** subrout ntrvb  **********************
c
      
      subroutine ntrvb_test(am,ac,ap,f,mm,nn,n,m)
      implicit none
      integer :: mm,nn,n,m
      real, pointer, dimension(:) :: am,ac,ap
      real, pointer, dimension(:,:) :: f
      integer :: i,k,nm,ii
c
cm     dimension am(nn),ac(nn),ap(nn),f(mm,nn)
c
c  ******** reduction of trid. matrix to an upper rigth matrix
c
!$OMP PARALLEL DO SHARED(ac,ap,am,f) PRIVATE(i,k)
      do 1 i=2,n
      ac(i)=ac(i)*ac(i-1)-ap(i-1)*am(i)
      ap(i)=ap(i)*ac(i-1)
      do 2 k=1,m
      f(k,i)=f(k,i)*ac(i-1)-f(k,i-1)*am(i)
    2 continue
    1 continue
!$OMP END PARALLEL  DO
c  ******** calculation of the unknown by backward elimination
c

      do 3 k=1,m
      f(k,n)=f(k,n)/ac(n)
    3 continue
      nm=n-1
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,ii,k)
      do 10 ii=1,nm
      i=n-ii
      do 11 k=1,m
      f(k,i)=(f(k,i)-ap(i)*f(k,i+1))/ac(i)
   11 continue
   10 continue
!$OMP END PARALLEL  DO
      return
      end
c
c     it inverts in 1 direction, vectors of n1m length
c     from 1, n2m     
c======================================================================                         
