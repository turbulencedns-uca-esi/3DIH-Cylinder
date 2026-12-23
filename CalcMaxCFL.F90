!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CalcMaxCFL.F90                                 !
!    CONTAINS: subroutine CalcMaxCFL                      !
!                                                         !
!    PURPOSE: Compute the maximum value of the local CFL  !
!     number per unit time step, max(|v_r|/dr +           !
!     |v_z|/dz). The azimuthal convection is implicit and !
!     does not enter                                      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcMaxCFL(cflm)
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qr,qz
      implicit none
      real(dp), intent(out) :: cflm
      real(dp) :: my_cflm,my_sum,qcf
      integer :: i,j,k

      my_cflm=0.d0
      my_sum=0.d0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j,k,qcf) &
!$OMP& REDUCTION(max:my_cflm) REDUCTION(+:my_sum)
      do k=kstart,kend
        do j=1,nr
          do i=1,nth
            qcf=abs((qr(i,j,k)+qr(i,j+1,k))*0.5d0*udx2rm(j)) &
               +abs((qz(i,j,k)+qz(i,j,k+1))*0.5d0*udx3m(k))
            my_cflm=max(my_cflm,qcf)
            my_sum=my_sum+qcf
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

!     max() ignores a NaN, the sum does not
      if(my_sum.ne.my_sum) my_cflm=huge(1.d0)
      call MPI_ALLREDUCE(my_cflm,cflm,1,MDP,MPI_MAX,MPI_COMM_WORLD,ierr)

      return
      end subroutine CalcMaxCFL
