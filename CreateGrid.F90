!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CreateGrid.F90                                 !
!    CONTAINS: subroutines CreateGrid, RadialGrid,        !
!     AxialGrid, SetIndices, SetDerivCoefs, WriteGridInfo !
!                                                         !
!    PURPOSE: Compute the indices, the grid, its metric   !
!     factors and the coefficients of the implicit        !
!     viscous terms                                       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CreateGrid
      use param
      implicit none
      integer :: i,j,k

!     inverse of the computational grid spacing in theta, r and z
      dx1 = 1.d0/(2.d0*pi/real(nth,dp))
      dx2 = 1.d0/(1.d0/real(nr,dp))
      dx3 = 1.d0/(1.d0/real(nz,dp))
      dx1q = dx1*dx1
      dx2q = dx2*dx2
      dx3q = dx3*dx3

      call SetIndices
!
!     AZIMUTHAL COORDINATE (uniform): thetac at faces, thetam at centres
!
      do i=1,n1
        thetac(i)= real(i-1,dp)/dx1
      end do
      do i=1,nth
        thetam(i)= (real(i-1,dp)+0.5d0)/dx1
      end do
!
!     RADIAL COORDINATE and its metric factors
!
      call RadialGrid(n2,r0,istr,str,rc)
      do j=1,nr
        rm(j)=(rc(j)+rc(j+1))*0.5d0
        g2rm(j)=(rc(j+1)-rc(j))*dx2
      end do
      do j=2,nr
        g2rc(j)=(rc(j+1)-rc(j-1))*dx2*0.5d0
      end do
      g2rc(1)=(rc(2)-rc(1))*dx2
      g2rc(n2)=(rc(n2)-rc(nr))*dx2
!
!     AXIAL COORDINATE and its metric factors
!
      call AxialGrid(n3,alx3,istr3,str3,zz)
      do k=1,nz
        zm(k)=(zz(k)+zz(k+1))*0.5d0
        g3rm(k)=(zz(k+1)-zz(k))*dx3
      enddo
      do k=2,nz
        g3rc(k)=(zz(k+1)-zz(k-1))*dx3*0.5d0
      enddo
      g3rc(1)=(zz(2)-zz(1))*dx3
      g3rc(n3)= (zz(n3)-zz(nz))*dx3
!
!     QUANTITIES FOR DERIVATIVES
!
      do k=1,nz
        udx3m(k) = dx3/g3rm(k)
        udx3c(k) = dx3/g3rc(k)
      end do
      udx3c(n3) = dx3/g3rc(n3)

      do j=1,nr
        rmsg2rm(j) = rm(j)/g2rm(j)
        udx1vis1(j) = 2.d0*dx1/(rm(j)**2*ren)
        udx2rm(j) = dx2/(g2rm(j)*rm(j))
        udx2m(j) = dx2/g2rm(j)
        udx2c(j) = dx2/g2rc(j)
        usrm(j) = 1.d0/rm(j)
        udx1qm(j) = dx1q/rm(j)**2
      end do
      udx2c(n2) = dx2/g2rc(n2)

!     at the axis 1/r is not used: qr = r*v_r vanishes there
      udx1vis2(1) = 1.d0
      usrc(1) = 1.d0
      udx1qc(1) = 1.d0
      do j=2,n2
        udx1vis2(j) = dx1/(rc(j)*ren)
        usrc(j) = 1.d0/rc(j)
        udx1qc(j) = dx1q/rc(j)**2
      end do

      call SetDerivCoefs

      return
      end subroutine CreateGrid

!==============================================================================
!     Radial faces x(1:n) from the axis to r = radius.
!       kstr = 0: uniform
!       kstr = 7: right half of a blend (weight strb) of uniform and
!                 Chebyshev-Gauss-Lobatto points on the diameter, which
!                 clusters the points at the side wall only

      subroutine RadialGrid(n,radius,kstr,strb,x)
      use precision_mod, only: dp
      use param, only: pi
      implicit none
      integer, intent(in) :: n,kstr
      real(dp), intent(in) :: radius,strb
      real(dp), intent(out) :: x(n)
      integer :: j
      real(dp) :: eta,rgl,dru

      if (kstr.eq.0) then
        do j=1,n
          x(j)=radius*(real(j-1,dp)/real(n-1,dp))
        end do
      else
        dru = 2.d0/real(2*(n-1),dp)
        do j=1,n
          eta = -1.d0 + real(n+j-2,dp)*dru
          rgl = dsin(0.5d0*pi*eta)
          x(j) = strb*rgl + (1.d0-strb)*eta
          x(j) = ((0.5d0*x(j) + 0.5d0)-0.5d0)*radius*2.d0
        enddo
        x(1) = 0.d0
        x(n) = radius
      end if

      return
      end subroutine RadialGrid

!==============================================================================
!     Axial faces x(1:n) from the lower wall to z = height.
!       kstr = 0: uniform
!       kstr = 6: Chebyshev points with int(strb) points clipped at each
!                 end; more clipping gives milder clustering
!       kstr = 7: blend (weight strb) of uniform and Chebyshev-Gauss-
!                 Lobatto points

      subroutine AxialGrid(n,height,kstr,strb,x)
      use precision_mod, only: dp
      use param, only: pi
      implicit none
      integer, intent(in) :: n,kstr
      real(dp), intent(in) :: height,strb
      real(dp), intent(out) :: x(n)
      integer :: k,nclip,nmo
      real(dp) :: eta,zgl,delet
      real(dp) :: etaz(n)

      if (kstr.eq.0) then
        do k=1,n
          x(k)=height*(real(k-1,dp)/real(n-1,dp))
        enddo
      else if (kstr.eq.6) then
        nclip = int(strb)
        nmo = n+nclip+nclip
        do k=1,n
          etaz(k)=cos(pi*(real(k+nclip,dp)-0.5d0)/real(nmo,dp))
        end do
        delet = etaz(1)-etaz(n)
        do k=2,n-1
          x(k) = height*(1.d0-etaz(k)/(0.5d0*delet))*0.5d0
        end do
      else
        do k=1,n
          eta = -1.d0 + real(k-1,dp)*(2.d0/real(n-1,dp))
          zgl = sin(0.5d0*pi*eta)
          x(k) = 0.5d0*height*(strb*zgl + (1.d0-strb)*eta) &
                 + 0.5d0*height
        enddo
      endif
      x(1) = 0.d0
      x(n) = height

      return
      end subroutine AxialGrid

!==============================================================================
!     Indices of the neighbouring cells. theta is periodic. At the axis
!     and at the walls the neighbour is the cell itself, and the flags
!     jmc,jpc,kmc,kpc (1 inside, 0 at a boundary) switch off the flux
!     through the boundary in the Poisson operator.

      subroutine SetIndices
      use param
      implicit none
      integer :: ic,jc,kc

      do ic=1,nth
        imv(ic)=ic-1
        ipv(ic)=ic+1
        if(ic.eq.1) imv(ic)=nth
        if(ic.eq.nth) ipv(ic)=1
!       cell on the opposite side of the axis
        isym(ic)=ic+nth/2
        if(isym(ic).gt.nth) isym(ic)=isym(ic)-nth
      enddo

      do kc=1,nz
        kmv(kc)=max(kc-1,1)
        kpv(kc)=min(kc+1,nz)
        kpc(kc)=kpv(kc)-kc
        kmc(kc)=kc-kmv(kc)
      enddo

      do jc=1,nr
        jmv(jc)=max(jc-1,1)
        jpv(jc)=min(jc+1,nr)
        jpc(jc)=jpv(jc)-jc
        jmc(jc)=jc-jmv(jc)
      enddo

      return
      end subroutine SetIndices

!==============================================================================
!     Coefficients of the second derivatives,
!       ap*f(next) + ac*f(centre) + am*f(previous),
!     on the non-uniform grid. With the boundary conditions included, a
!     coefficient that would point outside the domain is zero.

      subroutine SetDerivCoefs
      use param
      implicit none
      integer :: jm,jc,jp,km,kc,kp
      real(dp) :: a22,a22p,a22m
      real(dp) :: a33,a33m,a33p
      real(dp) :: ugmm,del1,del2
!
!  *******  radial derivatives of qt, qz and temperature (cell centres)
!
!     qt: (1/r) d/dr(r d(qt)/dr) - qt/r^2
!     qz, temperature: (1/r) d/dr(r d()/dr)
!
      do jc=1,nr
        jp=jc+1
        a22=dx2q/g2rm(jc)/rm(jc)
        a22p=a22*rc(jp)/g2rc(jp)
        a22m=a22*rc(jc)/g2rc(jc)
        if(jc.eq.1) a22m=0.d0
        ap1j(jc)=a22p
        am1j(jc)=a22m
        ac1j(jc)=-(a22p+a22m)-1.d0/rm(jc)**2
        ap3j(jc)=a22p
        am3j(jc)=a22m
        ac3j(jc)=-(a22p+a22m)
        apscj(jc)=a22p
        amscj(jc)=a22m
        acscj(jc)=-(a22p+a22m)
      end do
!
!     side wall. The wall is half a cell away from the last centre,
!     hence the factor 2. No-slip (inslwr=1) or free-slip (0).
!
      jc=nr
      jp=jc+1
      jm=jc-1
!     qt in the form (1/r^2) d/dr(r^3 d(qt/r)/dr), whose flux is the shear
!     stress and vanishes at a free-slip wall. The no-slip term belongs to
!     the diagonal, so that the explicit and implicit parts are the same.
      a22=dx2q/g2rm(jc)/rm(jc)**2
      ap1j(jc)=0.d0
      am1j(jc)=a22*rc(jc)**3/rm(jm)/g2rc(jc)
      ac1j(jc)=-a22*rc(jc)**3/rm(jc)/g2rc(jc)
      if(inslwr.eq.1) &
        ac1j(jc)=ac1j(jc)-a22*rc(jp)**3/rm(jc)/g2rc(jp)*2.d0
!     qz
      a22=dx2q/g2rm(jc)/rm(jc)
      ap3j(jc)=0.d0
      ac3j(jc)=-a22*rc(jc)/g2rc(jc)
      if(inslwr.eq.1) ac3j(jc)=ac3j(jc)-a22*rc(jp)/g2rc(jp)*2.d0
!     temperature: adiabatic
      apscj(jc)=0.d0
      acscj(jc)=-amscj(jc)
!
!  *******  radial derivatives of qr = r*v_r (r faces)
!
!     implicit part, r d/dr((1/r) d(qr)/dr)
!
      am2j(1)=0.d0
      ap2j(1)=0.d0
      ac2j(1)=1.d0
      am2j(n2)=0.d0
      ap2j(n2)=0.d0
      ac2j(n2)=1.d0
      do jc=2,nr
        jm=jc-1
        a22=rc(jc)*dx2q/g2rc(jc)
        a22p=1.d0/(rm(jc)*g2rm(jc))
        a22m=1.d0/(rm(jm)*g2rm(jm))
        ap2j(jc)=a22*a22p
        am2j(jc)=a22*a22m
        ac2j(jc)=-(a22*a22p+a22*a22m)
      end do
!
!     explicit part, the equivalent form d/dr(r d(qr/r)/dr) - qr/r^2;
!     jc=2 needs v_r at the axis and is done in ImplicitAndUpdateQR
!
      ap2je(1:2)=0.d0
      am2je(1:2)=0.d0
      ac2je(1:2)=0.d0
      do jc=3,nr
        jm=jc-1
        jp=jc+1
        ugmm = dx2q/g2rc(jc)
        a22p=rm(jc)/(rc(jp)*g2rm(jc))
        a22m=rm(jm)/(rc(jm)*g2rm(jm))
        a22= (rm(jc)/g2rm(jc) + rm(jm)/g2rm(jm))/rc(jc)
        ap2je(jc)=a22p*ugmm
        am2je(jc)=a22m*ugmm
        ac2je(jc)=-a22*ugmm  - 1.d0/rc(jc)**2
      end do
!
!  *******  axial derivative of qz (z faces); zero at both walls
!
      am3ck(1)=0.d0
      ap3ck(1)=0.d0
      ac3ck(1)=1.d0
      am3ck(n3)=0.d0
      ap3ck(n3)=0.d0
      ac3ck(n3)=1.d0
      do kc=2,nz
        km=kc-1
        a33=dx3q/g3rc(kc)
        ap3ck(kc)=a33/g3rm(kc)
        am3ck(kc)=a33/g3rm(km)
        ac3ck(kc)=-(ap3ck(kc)+am3ck(kc))
      enddo
!
!  *******  axial derivative of qt, qr (sk) and temperature (ssk),
!           at the cell centres
!
      do kc=1,nz
        kp=kc+1
        a33=dx3q/g3rm(kc)
        a33p=a33/g3rc(kp)
        a33m=a33/g3rc(kc)
        ap3sk(kc)=a33p
        am3sk(kc)=a33m
        ac3sk(kc)=-(a33p+a33m)
      enddo
!     no-slip (inslws, inslwn = 1) or free-slip (0) walls
      ac3sk(1)=-(ap3sk(1)+inslws*am3sk(1)*2.d0)
      am3sk(1)=0.d0
      ac3sk(nz)=-(am3sk(nz)+inslwn*ap3sk(nz)*2.d0)
      ap3sk(nz)=0.d0
!
!     temperature: fixed at the walls. Next to them, the three-point
!     formula through the wall value and two centres. Its wall term is
!     added in ImplicitAndUpdateTemp.
!
      do kc=2,nz-1
        ap3ssk(kc)=ap3sk(kc)
        am3ssk(kc)=am3sk(kc)
        ac3ssk(kc)=ac3sk(kc)
      enddo
      del1 = zm(1)-zz(1)
      del2 = zm(2)-zm(1)
      ap3ssk(1)=2.d0/(del2*(del1+del2))
      ac3ssk(1)=-2.d0/(del1*del2)
      am3ssk(1)=0.d0
      del1 = zz(n3)-zm(nz)
      del2 = zm(nz)-zm(nz-1)
      am3ssk(nz)=2.d0/(del2*(del1+del2))
      ac3ssk(nz)=-2.d0/(del1*del2)
      ap3ssk(nz)=0.d0

      return
      end subroutine SetDerivCoefs

!==============================================================================
!     Write the coordinates and metric factors: index, face, centre,
!     factor at the face, factor at the centre

      subroutine WriteGridInfo
      use param
      use mpih
      implicit none
      integer :: j,k,u

      if(myid.ne.master) return

      open(newunit=u,file='radcor.out',status='unknown')
      do j=1,n2
        write(u,345) j,rc(j),rm(j),g2rc(j),g2rm(j)
      end do
      close(u)
      open(newunit=u,file='axicor.out',status='unknown')
      do k=1,n3
        write(u,345) k,zz(k),zm(k),g3rc(k),g3rm(k)
      end do
      close(u)
 345  format(i5,4(2x,e23.15))

      return
      end subroutine WriteGridInfo
