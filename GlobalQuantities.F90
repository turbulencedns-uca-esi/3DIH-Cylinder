!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: GlobalQuantities.F90                           !
!    CONTAINS: subroutine GlobalQuantities                !
!                                                         !
!    PURPOSE: Compute the volume averages of v_z*T and of !
!     T, and write time, <v_z T>, <T> to nusse.out        !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine GlobalQuantities
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qz,temp
      implicit none
      integer :: ic,jc,kc
      real(dp) :: my_sum(2),glob(2),wt,tt,vol,fac2

      wt=0.d0
      tt=0.d0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc,kc,fac2) &
!$OMP& REDUCTION(+:wt,tt)
      do kc=kstart,kend
        do jc=1,nr
          fac2=rm(jc)*g2rm(jc)*g3rm(kc)
          do ic=1,nth
            wt=wt+temp(ic,jc,kc)*(qz(ic,jc,kc)+qz(ic,jc,kc+1))*0.5d0*fac2
            tt=tt+temp(ic,jc,kc)*fac2
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

      my_sum=(/ wt,tt /)
      call MPI_REDUCE(my_sum,glob,2,MDP,MPI_SUM,master, &
                      MPI_COMM_WORLD,ierr)
      if(myid.eq.master) then
        vol=1.d0/(pi*r0**2*alx3*dx1*dx2*dx3)
        write(95,'(3(1x,es22.14))') time,glob*vol
      endif

      return
      end subroutine GlobalQuantities
