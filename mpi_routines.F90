!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: mpi_routines.F90                               !
!    CONTAINS: subroutines block, mpi_workdistribution,   !
!     update_both_ghosts, update_upper_ghost,             !
!     update_lower_ghost, MpiAbort                        !
!                                                         !
!    PURPOSE: Domain decomposition into slabs, exchange   !
!     of the ghost planes between neighbouring slabs, and !
!     abort                                               !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     Split n items over p processes: range istart..iend of process
!     irank, and the number of items blcsz of each process

      subroutine block(n, p, irank, istart, iend, blcsz)
      implicit none
      integer,intent(in) :: n,p,irank
      integer,intent(out) :: istart,iend
      integer,dimension(0:p-1),intent(out) :: blcsz
      integer :: i

      do i=0,p-1
        blcsz(i) = (n+p-i-1)/p
      enddo
      istart = sum(blcsz(0:irank))-blcsz(irank)+1
      iend = istart+blcsz(irank)-1

      end subroutine block

!==============================================================================
!     Slabs of this process in z (kstart..kend, where the fields live), in
!     r (jstart..jend) and in the theta wave number (istart..iend), and the
!     sizes and offsets of all slabs for the transposes

      subroutine mpi_workdistribution
      use param
      use mpih
      use mpi_param
      implicit none
      integer :: i

      allocate(counti(0:numtasks-1),offseti(0:numtasks-1))
      allocate(countj(0:numtasks-1),offsetj(0:numtasks-1))
      allocate(countk(0:numtasks-1),offsetk(0:numtasks-1))

!     n1+1 = 2*n1mh rows hold real and imaginary parts of the modes
      call block(n1+1, numtasks, myid, istart, iend, counti)
      call block(nr, numtasks, myid, jstart, jend, countj)
      call block(nz, numtasks, myid, kstart, kend, countk)
      di=iend-istart+1
      dj=jend-jstart+1
      dk=kend-kstart+1

      if(min(n1+1,nr,nz).lt.numtasks) then
        if(myid.eq.0) write(6,*) 'Too many processes: at most ', &
          min(n1+1,nr,nz),' for this grid (nth+2, nr and nz)'
        call MpiAbort
      endif

      offseti(0)=0
      offsetj(0)=0
      offsetk(0)=0
      do i=1,numtasks-1
        offseti(i)= offseti(i-1) + counti(i-1)
        offsetj(i)= offsetj(i-1) + countj(i-1)
        offsetk(i)= offsetk(i-1) + countk(i-1)
      end do

      end subroutine mpi_workdistribution

!==============================================================================
!     Fill the ghost planes kstart-1 and kend+1 of q(n1,n2,:) from the
!     neighbouring slabs. The planes outside the walls are not touched.

      subroutine update_both_ghosts(n1,n2,q)
      use precision_mod, only: dp
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      real(dp), allocatable, dimension(:,:,:) :: q
      integer :: n1,n2
      integer :: nplane,my_down,my_up
      integer, parameter :: tag=1

      nplane=n1*n2
      my_down=myid-1
      my_up=myid+1
      if(myid .eq. 0) my_down=MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up=MPI_PROC_NULL

      call MPI_IRECV(q(1,1,kstart-1),nplane,MDP,my_down,tag, &
                     MPI_COMM_WORLD,req(1),ierr)
      call MPI_IRECV(q(1,1,kend+1),nplane,MDP,my_up,tag, &
                     MPI_COMM_WORLD,req(2),ierr)
      call MPI_ISEND(q(1,1,kend),nplane,MDP,my_up,tag, &
                     MPI_COMM_WORLD,req(3),ierr)
      call MPI_ISEND(q(1,1,kstart),nplane,MDP,my_down,tag, &
                     MPI_COMM_WORLD,req(4),ierr)
      call MPI_WAITALL(4,req,status,ierr)

      end subroutine update_both_ghosts

!==============================================================================
!     Fill only the upper ghost plane, kend+1

      subroutine update_upper_ghost(n1,n2,q)
      use precision_mod, only: dp
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      real(dp), allocatable, dimension(:,:,:) :: q
      integer :: n1,n2
      integer :: nplane,my_down,my_up
      integer, parameter :: tag=1

      nplane=n1*n2
      my_down=myid-1
      my_up=myid+1
      if(myid .eq. 0) my_down=MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up=MPI_PROC_NULL

      call MPI_IRECV(q(1,1,kend+1),nplane,MDP,my_up,tag, &
                     MPI_COMM_WORLD,req(1),ierr)
      call MPI_ISEND(q(1,1,kstart),nplane,MDP,my_down,tag, &
                     MPI_COMM_WORLD,req(2),ierr)
      call MPI_WAITALL(2,req,status,ierr)

      end subroutine update_upper_ghost

!==============================================================================
!     Fill only the lower ghost plane, kstart-1

      subroutine update_lower_ghost(n1,n2,q)
      use precision_mod, only: dp
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      real(dp), allocatable, dimension(:,:,:) :: q
      integer :: n1,n2
      integer :: nplane,my_down,my_up
      integer, parameter :: tag=1

      nplane=n1*n2
      my_down=myid-1
      my_up=myid+1
      if(myid .eq. 0) my_down=MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up=MPI_PROC_NULL

      call MPI_IRECV(q(1,1,kstart-1),nplane,MDP,my_down,tag, &
                     MPI_COMM_WORLD,req(1),ierr)
      call MPI_ISEND(q(1,1,kend),nplane,MDP,my_up,tag, &
                     MPI_COMM_WORLD,req(2),ierr)
      call MPI_WAITALL(2,req,status,ierr)

      end subroutine update_lower_ghost

!==============================================================================
!     Stop all processes; the barrier lets rank 0 print its message. Call
!     it only where every process does.

      subroutine MpiAbort
      use mpih
      implicit none
      flush(6)
      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
      end subroutine MpiAbort
