c***********************************************************************
      subroutine vmaxv
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3
      implicit none
      !real    :: vmax1,vmax2,vmax3
      real    :: my_vmax1,my_vmax2,my_vmax3
      integer :: i,j,k
      real, allocatable, dimension(:) :: vmax1_glo,vmax2_glo,vmax3_glo
      
      allocate(vmax1_glo(1:numtasks))
      allocate(vmax2_glo(1:numtasks))
      allocate(vmax3_glo(1:numtasks))
      
cm=====================
        my_vmax1=-100.d0
        my_vmax2=-100.d0
        my_vmax3=-100.d0
cm=====================
!m        vmax1=0.d0
!m        vmax2=0.d0
!m        vmax3=0.d0

cm        do 312 k=1,n3m
        do k=kstart,kend
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)
!$OMP$ REDUCTION(max:my_vmax1,my_vmax2,my_vmax3)
          do j=2,n2m
            do i=1,n1m
cm==================================================
cm              vmax1 = max(vmax1,abs(q1(i,j,k)))
cm              vmax2 = max(vmax2,abs(q2(i,j,k)))
cm              vmax3 = max(vmax3,abs(q3(i,j,k)))
cm==================================================
              my_vmax1 = max(my_vmax1,abs(q1(i,j,k)))
              my_vmax2 = max(my_vmax2,abs(q2(i,j,k)))
              my_vmax3 = max(my_vmax3,abs(q3(i,j,k)))
cm==================================================
!$OMP  END PARALLEL DO
       enddo
       enddo
       enddo
cm==================================================

      call MPI_ALLGATHER(my_vmax1, 1, MDP, vmax1_glo, 1, MDP,
     &     MPI_COMM_WORLD,ierr)
     
      call MPI_ALLGATHER(my_vmax2, 1, MDP, vmax2_glo, 1, MDP,
     &     MPI_COMM_WORLD,ierr)
     
      call MPI_ALLGATHER(my_vmax3, 1, MDP, vmax3_glo, 1, MDP,
     &     MPI_COMM_WORLD,ierr)
     
      vmax(1) = maxval(vmax1_glo(1:numtasks))
      vmax(2) = maxval(vmax2_glo(1:numtasks))
      vmax(3) = maxval(vmax3_glo(1:numtasks))
      
      if(allocated(vmax1_glo)) deallocate(vmax1_glo)
      if(allocated(vmax2_glo)) deallocate(vmax2_glo)
      if(allocated(vmax3_glo)) deallocate(vmax3_glo)
     
cm==================================================
!m      call MPI_ALLREDUCE(my_vmax1, vmax1, 1, MDP, MPI_MAX,
!m     &     MPI_COMM_WORLD, ierr)
!m     
!m      call MPI_ALLREDUCE(my_vmax2, vmax2, 1, MDP, MPI_MAX,
!m     &     MPI_COMM_WORLD, ierr)
!m     
!m      call MPI_ALLREDUCE(my_vmax3, vmax3, 1, MDP, MPI_MAX,
!m     &     MPI_COMM_WORLD, ierr)
cm 
!m       vmax(1) = vmax1
!m       vmax(2) = vmax2
!m       vmax(3) = vmax3
c       
      return   
      end     
