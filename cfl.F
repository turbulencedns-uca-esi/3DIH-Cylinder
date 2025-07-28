
c***********************************************************************
                                          
c***********************************************************************
      subroutine cfl(cflm)
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: q2,q3
      implicit none
      real    :: cflm, my_cflm
      integer :: i,j,k,ip,jp,kp
      real :: qcf
      real, allocatable, dimension(:) :: cflm_glo
      
      allocate(cflm_glo(1:numtasks))
     
      my_cflm=-100.d0
c                                                                       
      cflm=0.d0
      
cm      do 7 k=1,n3m
      do k=kstart,kend
        kp=k+1
!$OMP  PARALLEL DO DEFAULT(SHARED) REDUCTION(max:my_cflm)
!$OMP$ PRIVATE(jp,ip,qcf,i,j)
        do j=1,n2m
          jp=j+1
          do i=1,n1m
            ip=ipv(i)
            qcf=((
     %           +abs((q2(i,j,k)+q2(i,jp,k))*0.5d0*udx2rm(j)))
     %           +abs((q3(i,j,k)+q3(i,j,kp))*0.5d0*udx3m(k)))

cm===============================================================                
cm                cflm = max(cflm,qcf)
cm===============================================================
            my_cflm = max(my_cflm,qcf)
cm===============================================================
!$OMP  END PARALLEL DO
      enddo
      enddo
      enddo
cm
            
      call MPI_ALLGATHER(my_cflm, 1, MDP, cflm_glo, 1, MDP,
     &     MPI_COMM_WORLD, ierr)
     
      cflm = maxval(cflm_glo(1:numtasks))


!m      call MPI_ALLREDUCE(my_cflm, cflm, 1, MDP, MPI_MAX,
!m     &     MPI_COMM_WORLD, ierr)
cm
      
      if(allocated(cflm_glo)) deallocate(cflm_glo)

      return  
      end                                                               
