!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolvePressureCorrection.F90                    !
!    CONTAINS: subroutine SolvePressureCorrection         !
!                                                         !
!    PURPOSE: Solve the Poisson equation for the pressure !
!     correction directly. On entry dph is the divergence !
!     computed by CalcLocalDivergence, on return the      !
!     correction                                          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolvePressureCorrection
      use param
      use lapack_blas
      use matrix_transpose
      use mpi_param, only: istart,iend,kstart,kend
      use local_arrays, only: dph
      implicit none
      real(dp), allocatable, dimension(:,:,:) :: dpht,coef
      real(dp), allocatable, dimension(:,:) :: up
      real(dp) :: piv,den
      integer :: i,j,k,ldm
!
!     FFT in theta: the real parts of the n1mh modes are stored first,
!     then the imaginary parts
!
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(xa,xr,i,j,k)
      do k=kstart,kend
        do j=1,nr
          do i=1,nth
            xr(i)=dph(i,j,k)
          end do
          call dfftw_execute_dft_r2c(fwd_plan,xr,xa)
          do i=1,n1mh
            dph(i,j,k)=real(xa(i),dp)/nth
            dph(i+n1mh,j,k)=dimag(xa(i))/nth
          end do
        end do
        dph(:,n2,k)=0.d0
      end do
!$OMP END PARALLEL DO

      allocate(dpht(istart:iend,1:n2,1:n3))
      allocate(coef(istart:iend,1:n2,1:n3))
      allocate(up(istart:iend,1:n2))
      call PackZ_UnpackPhi(n1,n2,n3,dph,dpht)
!
!     to the eigenvectors of the axial operator; all (theta,r) lines in
!     one matrix product
!
      ldm=(iend-istart+1)*n2
      call dgemm('n','t',ldm,nz,nz,1.d0,dpht,ldm,zmmt,n3,0.d0,coef,ldm)
!
!     one tridiagonal system in r per theta mode and eigenvector. The
!     matrix is diagonally dominant, no pivoting needed.
!
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j,k,piv,den,up)
      do k=1,nz
        do i=istart,iend
          piv=1.d0/(acphj(i,1)+wr(k))
          up(i,1)=apphj(1)*piv
          coef(i,1,k)=coef(i,1,k)*piv
        enddo
        do j=2,nr
          do i=istart,iend
            den=acphj(i,j)+wr(k)-amphj(j)*up(i,j-1)
!     the mean pressure is arbitrary: its system is singular, and the
!     last pivot is only round-off. Set that value to zero.
            if(j.eq.nr.and.k.eq.nz.and. &
               (i.eq.1.or.i.eq.n1mh+1)) den=huge(1.d0)
            piv=1.d0/den
            up(i,j)=apphj(j)*piv
            coef(i,j,k)=(coef(i,j,k)-amphj(j)*coef(i,j-1,k))*piv
          enddo
        enddo
        do j=nr-1,1,-1
          do i=istart,iend
            coef(i,j,k)=coef(i,j,k)-up(i,j)*coef(i,j+1,k)
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO
!
!     back to z planes, and inverse FFT
!
      call dgemm('n','t',ldm,nz,nz,1.d0,coef,ldm,zmm,n3,0.d0,dpht,ldm)
      call PackPhi_UnpackZ(n1,n2,n3,dpht,dph)
      deallocate(dpht,coef,up)

!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(xa,xr,i,j,k)
      do k=kstart,kend
        do j=1,nr
          do i=1,n1mh
            xa(i)=cmplx(dph(i,j,k),dph(i+n1mh,j,k),dp)
          end do
          call dfftw_execute_dft_c2r(bck_plan,xa,xr)
          do i=1,nth
            dph(i,j,k)=xr(i)
          end do
        end do
      end do
!$OMP END PARALLEL DO

      return
      end subroutine SolvePressureCorrection
