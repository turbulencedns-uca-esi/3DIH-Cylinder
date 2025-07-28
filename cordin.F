
c**************************************************************
c
      subroutine cordin
      use mpih                                                 
      use param                                                 
      implicit none
      integer  :: i,j,k
      real :: x2,x3
      integer  :: n3mo,nclip
      real :: a,b,dzu,etau,zgl,etain,delet
      real, dimension(1:m3+700) :: etazm
      real, dimension(1:m3) :: etaz

c     real   rint,rext,x3,alx3
c     real   xn11,r0,x2dp,rcdp,xx1,xx2
cm      pi=2.d0*asin(1.d0)
c
c     AZIMUTHAL COORDINATE DEFINITION
c
      do i=1,n1                                                      
        thetac(i)= real(i-1)/dx1
      end do
      do i=1,n1m                                                     
        thetam(i)= (real(i-1)+0.5d0)/dx1 
      end do
c
c     RADIAL COORDINATE DEFINITION
c
      rint = 0.d0
      rext = r0
c
c     UNIFORM GRID
c
      if (istr.eq.0) then
        do  j=1,n2
         x2=real(j-1)/real(n2m)
         rc(j)= r0*x2
        end do
      end if
c
cm=======================================
      if (istr.eq.7) then
        call radialgrid
        do j=1,n2
          rc(j) = rc(j) * r0 * 2.0d0
        enddo
      endif
cm=======================================
c     STAGGERED COORDINATES AND
c     METRIC QUANTITIES
c
      do j=1,n2m
        rm(j)=(rc(j)+rc(j+1))*0.5d0
        g2rm(j)=(rc(j+1)-rc(j))*dx2
      end do
      do j=2,n2m
        g2rc(j)=(rc(j+1)-rc(j-1))*dx2*0.5d0
      end do
      g2rc(1)=(rc(2)-rc(1))*dx2
      g2rc(n2)=(rc(n2)-rc(n2m))*dx2
c
c     AXIAL COORDINATE DEFINITION
c
c
c     UNIFORM GRID
c
c       write(6,*) istr3,alx3
      if (istr3.eq.0) then
        do k=1,n3
          x3=real(k-1)/real(n3m)
          etaz(k)=alx3*x3
          zz(k)=etaz(k)
c          write(6,*)k,zz(k)
        enddo
      endif
cm---------------------------------------
      if(istr3.eq.6) then
      nclip = int(str3)
      n3mo = n3+nclip+nclip
      do k=1,n3mo
        etazm(k)=+cos(pi*(float(k)-0.5)/float(n3mo))
      end do
      do k=1,n3
        etaz(k)=etazm(k+nclip)
      end do
      delet = etaz(1)-etaz(n3)
      etain = etaz(1)
      do k=1,n3
        etaz(k)=etaz(k)/(0.5*delet)
      end do
      zz(1) = 0.
      do k=2,n3m
        zz(k) = alx3*(1.-etaz(k))*0.5
      end do
      zz(n3) = alx3
      endif
cm---------------------------------------
c     Stretching of Chebyshev-Gauss-Lobatto points
      if (istr3.eq.7) then
      a=-1.d0
      b=1.d0
      dzu= (b-a)/n3m
      do k =1,n3
!etau: uniform grid coordinates in [-1,1]
!zgl: Chebyshev-Gauss-Lobatto points in [-1,1]
        etau = a + real(k-1) * dzu 
        zgl= sin(0.5d0*pi*etau)
!etaz(k) : stretching of zgl
        etaz(k) = str3* zgl + (1.d0-str3)*etau 
        !write(21,*)i, zgl,etau, etaz(i)
      enddo
      
      a=0.d0
      b=alx3
      do k=1,n3
!zz: grid points in [0,1]
        zz(k) = 0.5*(b-a)*etaz(k) + 0.5*(a+b)
      !write(21,*)k,zz(k)
      enddo
      endif
cm-----------------------------------------
c
c     STAGGERED COORDINATES AND
c     METRIC QUANTITIES
c
      do k=1,n3m
        zm(k)=(zz(k)+zz(k+1))*0.5d0
        g3rm(k)=(zz(k+1)-zz(k))*dx3
      enddo
      do k=2,n3m
        g3rc(k)=(zz(k+1)-zz(k-1))*dx3*0.5d0
      enddo
      g3rc(1)=(zz(2)-zz(1))*dx3
      g3rc(n3)= (zz(n3)-zz(n3m))*dx3
c
c     WRITE GRID INFORMATION
c
cm====================================================
      if(myid.eq.0) then
      open(unit=98,file='radcor.out',status='unknown')
      do j=1,n2
        write(98,345) j,rc(j),rm(j),g2rc(j),g2rm(j)
      end do
      close(98)
      open(unit=78,file='axicor.out',status='unknown')
      do k=1,n3
        write(78,345) k,zz(k),zm(k),g3rc(k),g3rm(k)
      end do
      close(78)
 345  format(i4,4(2x,e23.15))
      endif
cm===================================================
c
c     QUANTITIES FOR DERIVATIVES
c
      do k=1,n3m
        udx3m(k) = dx3/g3rm(k)
        udx3c(k) = dx3/g3rc(k)
      end do
      udx3c(n3) = dx3/g3rc(n3)

      do j=1,n2m
        rmsg2rm(j) = rm(j)/g2rm(j)
        usg2rc(j) = 1.d0/g2rc(j)
        udx1vis1(j) = 2.d0*dx1/(rm(j)**2*ren)
        udx2rm(j) = dx2/(g2rm(j)*rm(j))
        udx2m(j) = dx2/g2rm(j)
        udx2c(j) = dx2/g2rc(j)
        usrm(j) = 1.d0/rm(j)
        udx1qm(j) = dx1q/rm(j)**2
      end do

      usg2rc(n2) = 1.d0/g2rc(n2)
      udx2c(n2) = dx2/g2rc(n2)

       udx1vis2(1) = 1.d0
       usrc(1) = 1.d0
       udx1qc(1) = 1.d0
      do j=2,n2
       udx1vis2(j) = dx1/(rc(j)*ren)
       usrc(j) = 1.d0/rc(j)
       udx1qc(j) = dx1q/rc(j)**2
      end do

      return                                                            
      end                                                               
