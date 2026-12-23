!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CheckMaxVel.F90                                !
!    CONTAINS: subroutine CheckMaxVel                     !
!                                                         !
!    PURPOSE: Compute the maximum of |v_theta|, |r v_r|   !
!     and |v_z| (vmax), to detect a diverging run. A NaN  !
!     gives a huge value                                  !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CheckMaxVel
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz
      implicit none
      real(dp) :: my_vmax(3),v1,v2,v3,my_sum
      integer :: i,j,k

      v1=0.d0
      v2=0.d0
      v3=0.d0
      my_sum=0.d0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j,k) &
!$OMP& REDUCTION(max:v1,v2,v3) REDUCTION(+:my_sum)
      do k=kstart,kend
        do j=1,nr
          do i=1,nth
            v1=max(v1,abs(qt(i,j,k)))
            v2=max(v2,abs(qr(i,j,k)))
            v3=max(v3,abs(qz(i,j,k)))
            my_sum=my_sum+abs(qt(i,j,k))+abs(qr(i,j,k))+abs(qz(i,j,k))
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

      my_vmax=(/ v1,v2,v3 /)
      if(my_sum.ne.my_sum) my_vmax=huge(1.d0)
      call MPI_ALLREDUCE(my_vmax,vmax,3,MDP,MPI_MAX,MPI_COMM_WORLD,ierr)

      return
      end subroutine CheckMaxVel
