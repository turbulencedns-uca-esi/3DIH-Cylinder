!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: TridiagSolvers.F90                             !
!    CONTAINS: subroutines SolveImpTheta, SolveImpRadial, !
!                                                         !
!    PURPOSE: The three factors (theta, r and z) of the   !
!     implicit viscous problem for one variable. They     !
!     invert (1 - beta*A) in place on rhs, with A         !
!     tridiagonal in one direction                        !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     The diagonals of the r and z factors depend on the solved index
!     only, and are dominated by the main diagonal, so they are factored
!     once and the elimination runs over whole planes without pivoting.
!
!==============================================================================
!     Periodic systems in theta for m lines at a time: solves
!       am(j,i)*x(j,i-1) + ac(j,i)*x(j,i) + ap(j,i)*x(j,i+1) = f(j,i)
!     for i = 1..n, with x(j,0) = x(j,n) and x(j,n+1) = x(j,1); x
!     replaces f. The last unknown is eliminated from the others, which
!     form an ordinary tridiagonal system, and found from the last row.
!     No pivoting: the convective part of the matrix is antisymmetric, so
!     the pivots stay positive also at the large azimuthal CFL numbers
!     near the axis. The loop over lines is the inner one, to vectorise.

      subroutine SolveImpTheta(m,n,am,ac,ap,f)
      use precision_mod, only: dp
      implicit none
      integer, intent(in) :: m,n
      real(dp), intent(in), dimension(m,n) :: am,ac,ap
      real(dp), intent(inout) :: f(m,n)
      real(dp) :: up(m,n),z(m,n),piv
      integer :: i,j

!     z is the response to the last unknown
      do j=1,m
        piv=1.d0/ac(j,1)
        up(j,1)=ap(j,1)*piv
        f(j,1)=f(j,1)*piv
        z(j,1)=-am(j,1)*piv
      enddo
      do i=2,n-1
        do j=1,m
          piv=1.d0/(ac(j,i)-am(j,i)*up(j,i-1))
          up(j,i)=ap(j,i)*piv
          f(j,i)=(f(j,i)-am(j,i)*f(j,i-1))*piv
          z(j,i)=-am(j,i)*z(j,i-1)*piv
        enddo
      enddo
      do j=1,m
        z(j,n-1)=z(j,n-1)-up(j,n-1)
      enddo
      do i=n-2,1,-1
        do j=1,m
          f(j,i)=f(j,i)-up(j,i)*f(j,i+1)
          z(j,i)=z(j,i)-up(j,i)*z(j,i+1)
        enddo
      enddo
      do j=1,m
        f(j,n)=(f(j,n)-ap(j,n)*f(j,1)-am(j,n)*f(j,n-1)) &
              /(ac(j,n)+ap(j,n)*z(j,1)+am(j,n)*z(j,n-1))
      enddo
      do i=1,n-1
        do j=1,m
          f(j,i)=f(j,i)+z(j,i)*f(j,n)
        enddo
      enddo

      return
      end subroutine SolveImpTheta

!==============================================================================
!     Radial factor: solves (1 - betadx*(am,ac,ap)) x = rhs for rows
!     js..je of every (theta,z) line; x replaces rhs(:,js:je,:)

      subroutine SolveImpRadial(js,je,betadx,amj,acj,apj)
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: rhs
      implicit none
      integer, intent(in) :: js,je
      real(dp), intent(in) :: betadx
      real(dp), intent(in), dimension(n2) :: amj,acj,apj
      real(dp) :: piv(n2),up(n2),lo(n2)
      integer :: ic,jc,kc

      piv(js) = 1.d0/(1.d0-acj(js)*betadx)
      up(js) = -apj(js)*betadx*piv(js)
      do jc=js+1,je
        lo(jc) = -amj(jc)*betadx
        piv(jc) = 1.d0/(1.d0-acj(jc)*betadx-lo(jc)*up(jc-1))
        up(jc) = -apj(jc)*betadx*piv(jc)
      enddo

!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc,kc)
      do kc=kstart,kend
        do ic=1,nth
          rhs(ic,js,kc) = rhs(ic,js,kc)*piv(js)
        enddo
        do jc=js+1,je
          do ic=1,nth
            rhs(ic,jc,kc) = (rhs(ic,jc,kc)-lo(jc)*rhs(ic,jc-1,kc)) &
                            *piv(jc)
          enddo
        enddo
        do jc=je-1,js,-1
          do ic=1,nth
            rhs(ic,jc,kc) = rhs(ic,jc,kc)-up(jc)*rhs(ic,jc+1,kc)
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

      return
      end subroutine SolveImpRadial

!==============================================================================
!     Axial factor: solves (1 - betadx*(am,ac,ap)) x = rhs for planes
!     ks..nz of every (theta,r) line; x replaces rhs. Planes below ks are
!     set to zero (qz at the lower wall). Uses the transpose to slabs in r.

      subroutine SolveImpAxial(ks,betadx,amk,ack,apk)
      use param
      use matrix_transpose
      use mpi_param, only: jstart,jend
      use local_arrays, only: rhs
      implicit none
      integer, intent(in) :: ks
      real(dp), intent(in) :: betadx
      real(dp), intent(in), dimension(n3) :: amk,ack,apk
      real(dp), allocatable, dimension(:,:,:) :: rhst
      real(dp) :: piv(n3),up(n3),lo(n3)
      integer :: ic,jc,kc

      piv(ks) = 1.d0/(1.d0-ack(ks)*betadx)
      up(ks) = -apk(ks)*betadx*piv(ks)
      do kc=ks+1,nz
        lo(kc) = -amk(kc)*betadx
        piv(kc) = 1.d0/(1.d0-ack(kc)*betadx-lo(kc)*up(kc-1))
        up(kc) = -apk(kc)*betadx*piv(kc)
      enddo

      allocate(rhst(1:n1,jstart:jend,1:n3))
      call PackZ_UnpackR(n1,n2,n3,rhs,rhst)

!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc,kc)
      do jc=jstart,jend
        do kc=1,ks-1
          rhst(:,jc,kc) = 0.d0
        enddo
        do ic=1,nth
          rhst(ic,jc,ks) = rhst(ic,jc,ks)*piv(ks)
        enddo
        do kc=ks+1,nz
          do ic=1,nth
            rhst(ic,jc,kc) = (rhst(ic,jc,kc)-lo(kc)*rhst(ic,jc,kc-1)) &
                             *piv(kc)
          enddo
        enddo
        do kc=nz-1,ks,-1
          do ic=1,nth
            rhst(ic,jc,kc) = rhst(ic,jc,kc)-up(kc)*rhst(ic,jc,kc+1)
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

      call PackR_UnpackZ(n1,n2,n3,rhst,rhs)
      deallocate(rhst)

      return
      end subroutine SolveImpAxial
