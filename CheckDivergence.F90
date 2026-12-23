!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CheckDivergence.F90                            !
!    CONTAINS: subroutine CheckDivergence                 !
!                                                         !
!    PURPOSE: Compute the maximum of the absolute value   !
!     of the velocity divergence                          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CheckDivergence(qmax)
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz
      implicit none
      real(dp), intent(out) :: qmax
      integer :: ic,jc,kc,ip
      real(dp) :: dqcap,my_qmax,my_sum

      my_qmax=0.d0
      my_sum=0.d0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc,kc,ip,dqcap) &
!$OMP& REDUCTION(max:my_qmax) REDUCTION(+:my_sum)
      do kc=kstart,kend
        do jc=1,nr
          do ic=1,nth
            ip=ipv(ic)
            dqcap=((qt(ip,jc,kc)-qt(ic,jc,kc))*dx1 &
                  +(qr(ic,jc+1,kc)-qr(ic,jc,kc))*udx2m(jc))*usrm(jc) &
                  +(qz(ic,jc,kc+1)-qz(ic,jc,kc))*udx3m(kc)
            my_qmax=max(my_qmax,abs(dqcap))
            my_sum=my_sum+abs(dqcap)
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

      if(my_sum.ne.my_sum) my_qmax=huge(1.d0)
      call MPI_ALLREDUCE(my_qmax,qmax,1,MDP,MPI_MAX,MPI_COMM_WORLD,ierr)
      qqmax=qmax

      return
      end subroutine CheckDivergence
