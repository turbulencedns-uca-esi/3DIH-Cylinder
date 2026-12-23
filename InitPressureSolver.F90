!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: InitPressureSolver.F90                         !
!    CONTAINS: subroutine InitPressureSolver              !
!                                                         !
!    PURPOSE: Set up the direct solver of the Poisson     !
!     equation: FFT plans, modified wave numbers,         !
!     coefficients in r and z, and the eigenvectors of    !
!     the axial operator                                  !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine InitPressureSolver
      use mpih
      use param
      use lapack_blas
      implicit none
      integer, parameter :: FFTW_ESTIMATE=64
      integer :: ic,jc,jp,kc,j,k,info
      real(dp) :: a22icc,a22icp,a33icc,a33icp,ugmmm
      real(dp), allocatable :: off(:),work(:),vec(:,:)

      call dfftw_plan_dft_r2c_1d(fwd_plan,nth,xr,xa,FFTW_ESTIMATE)
      call dfftw_plan_dft_c2r_1d(bck_plan,nth,xa,xr,FFTW_ESTIMATE)
!
!     modified wave number of the second difference in theta
!
      do ic=1,n1mh
        ak1(ic)=2.d0*(1.d0-dcos(real(ic-1,dp)*2.d0*pi/real(nth,dp)))*dx1q
      enddo
!
!     tridiagonal matrix coefficients in r, with zero normal derivative
!     at the axis and at the side wall
!
      do jc=1,nr
        jp=jpv(jc)
        a22icc=rc(jc)*jmc(jc)*dx2q/g2rc(jc)
        a22icp=rc(jp)*jpc(jc)*dx2q/g2rc(jp)
        ugmmm=1.0d0/(rm(jc)*g2rm(jc))
        amphj(jc)=a22icc*ugmmm
        apphj(jc)=a22icp*ugmmm
        acphjj(jc)=-(amphj(jc)+apphj(jc))
!     the diagonal includes the wave number; real parts of the modes are
!     stored in rows 1..n1mh and imaginary parts in the next n1mh
        do ic=1,n1mh
          acphj(ic,jc)=acphjj(jc)-ak1(ic)/rm(jc)**2
          acphj(ic+n1mh,jc)=acphj(ic,jc)
        enddo
      enddo
!
!     tridiagonal matrix coefficients in z, with zero normal derivative
!     at both walls
!
      do kc=1,nz
        a33icc=kmc(kc)*dx3q/g3rc(kc)
        a33icp=kpc(kc)*dx3q/g3rc(kc+1)
        ugmmm=1.0d0/g3rm(kc)
        amphk(kc)=a33icc*ugmmm
        apphk(kc)=a33icp*ugmmm
        acphk(kc)=-(amphk(kc)+apphk(kc))
      enddo
!
!     Eigenvalues wr and eigenvectors zmm of the matrix in z, and the
!     inverse zmmt of zmm. Scaled with the square root of the cell size
!     the matrix is symmetric, so its eigenvalues are real, its
!     eigenvectors orthogonal and the inverse is a transpose.
!
      allocate(off(nz),work(2*nz),vec(nz,nz))
      do k=1,nz
        wr(k)=acphk(k)
        if(k.lt.nz) off(k)=dsqrt(apphk(k)*amphk(k+1))
      enddo
      call dstev('V',nz,wr,off,vec,nz,work,info)
      if(info.ne.0) then
        if(myid.eq.0) write(6,*) 'InitPressureSolver: the ', &
          'eigenvalues of the axial operator could not be computed'
        call MpiAbort
      endif
!     ascending order: the last one is the constant mode, exactly zero
      wr(nz)=0.d0
      zmm=0.d0
      zmmt=0.d0
      do j=1,nz
        do k=1,nz
          zmm(k,j)=vec(k,j)/dsqrt(g3rm(k))
          zmmt(j,k)=vec(k,j)*dsqrt(g3rm(k))
        enddo
      enddo
      deallocate(off,work,vec)

      return
      end subroutine InitPressureSolver
