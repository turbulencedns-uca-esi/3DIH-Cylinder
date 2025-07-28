c***********************************************************************
      subroutine inirea
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: dens,q2,q3,q1
      use param
      IMPLICIT NONE
      real ::  aaa
      character*70 :: filcnw2
      integer :: ihist,is
      integer :: n1o,n2o,n3o,n3om
      integer :: istro3,j,i,kstarto,kendo,istro
      integer (kind=MPI_ADDRESS_KIND) :: extent,lb
      real :: stro3,stro
      real :: intinfo(1:4)
      real, allocatable, dimension(:,:,:) :: densold,q2old,q3old,q1old
      integer, parameter :: ghosts = 10 ! min(ghosts) = 1
      integer           :: kstartog,kendog
      integer, allocatable, dimension(:) :: countko

      
!EP   Reading old grid information by rank0
      if (myid .eq. 0) then
      filcnw2 = 'continua_grid.dat'
      open(13,file=filcnw2,status='unknown')
      rewind(13)                                                      
      read(13,*) n1o,n2o,n3o
      read(13,*) aaa,time
      read(13,*) istro,stro
      read(13,*) istro3,stro3
      close(13)
      endif
      
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
!EP   Bcasting old grid information and time
      call MPI_BCAST(n1o,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(n2o,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(n3o,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(istro,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(stro,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(istro3,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(stro3,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(time,1,MPI_DOUBLE,0,MPI_COMM_WORLD,ierr)
      
!EP   Check whether grid specifications have been updated
      if(n2o.ne.n2.or.n3o.ne.n3.or.n1o.ne.n1
     & .or.istro3.ne.istr3.or.stro3.ne.str3.or.istro.ne.istr.or.
     & stro.ne.str) then
      if(myid.eq.0) write(*,*) "Interpolating new grid"
      if(n1.gt.n1o*2.or.n2.gt.n2o*2.or.n3.gt.n3o*2) then
      if(myid.eq.0) write(*,*) "New grid resolution can not be more
     & than twice the old resolution"
      call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      endif

      n3om = n3o - 1
      
      intinfo(1) = istro3
      intinfo(2) = stro3

      call MPI_BARRIER(MPI_COMM_WORLD,ierr)

      allocate(countko(0:numtasks-1))

      call block(n3o-1, numtasks, myid, kstarto, kendo, countko) 

      kstartog = max(kstarto-ghosts,1)
      kendog   = min(kendo+ghosts,n3om)
      
      lb=0
      call MPI_TYPE_GET_EXTENT(MPI_DOUBLE_PRECISION,lb,extent,ierr)
!EP   dens
      allocate(densold(1:n1o,0:n2o,kstartog-1:kendog+1))

      call mpi_read_continua(n1o,n2o,n3o,kstartog,kendog,4
     & ,densold(1:n1o,1:n2o,kstartog-1:kendog+1))

      if(myid.eq.numtasks-1) then
      do j=0,n2o
      do i=1,n1o
      densold(i,j,n3o) = 0.0
      enddo
      enddo
      endif

      call interp(densold,dens(1:n1,1:n2,kstart:kend),n1o,n2o,n3o,
     & istro,stro,istro3,stro3,4,kstartog,kendog)

      deallocate(densold)

!EP   q1
      allocate(q1old(1:n1o,0:n2o,kstartog-1:kendog+1))

      call mpi_read_continua(n1o,n2o,n3o,kstartog,kendog,1,
     & q1old(1:n1o,1:n2o,kstartog-1:kendog+1))

      if(myid.eq.numtasks-1) then
      do j=0,n2o
      do i=1,n1o
      q1old(i,j,n3o) = 0.0
      enddo
      enddo
      endif

      call interp(q1old,q1(1:n1,1:n2,kstart:kend),n1o,n2o,n3o,
     & istro,stro,istro3,stro3,1,kstartog,kendog)

      deallocate(q1old)

!EP   q2
      allocate(q2old(1:n1o,0:n2o,kstartog-1:kendog+1))

      call mpi_read_continua(n1o,n2o,n3o,kstartog,kendog,2,
     & q2old(1:n1o,1:n2o,kstartog-1:kendog+1))

      if(myid.eq.numtasks-1) then
      do j=0,n2o
      do i=1,n1o
      q2old(i,j,n3o) = 0.0
      enddo
      enddo
      endif

      call interp(q2old,q2(1:n1,1:n2,kstart:kend),n1o,n2o,n3o,
     & istro,stro,istro3,stro3,2,kstartog,kendog)

      deallocate(q2old)

!EP   q3
      allocate(q3old(1:n1o,0:n2o,kstartog-1:kendog+1))
      filcnw2 = 'continua_q3.dat'

      call mpi_read_continua(n1o,n2o,n3o,kstartog,kendog,3,
     & q3old(1:n1o,1:n2o,kstartog-1:kendog+1))

      if(myid.eq.numtasks-1) then
      do j=0,n2o
      do i=1,n1o
      q3old(i,j,n3o) = 0.0
      enddo
      enddo
      endif

      call interp(q3old,q3(1:n1,1:n2,kstart:kend),n1o,n2o,n3o,
     & istro,stro,istro3,stro3,3,kstartog,kendog)

      deallocate(q3old)

      else

!EP   One to one HDF continua read
      call mpi_read_continua(n1,n2,n3,kstart,kend,4,dens)
      call mpi_read_continua(n1,n2,n3,kstart,kend,1,q1)
      call mpi_read_continua(n1,n2,n3,kstart,kend,2,q2)
      call mpi_read_continua(n1,n2,n3,kstart,kend,3,q3)
      

      endif

      if(myid.eq.numtasks-1) then
      do j=1,n2
      do i=1,n1
      dens(i,j,n3) = 1.0
      q1(i,j,n3) = 0.0
      q2(i,j,n3) = 0.0
      q3(i,j,n3) = 0.0
      enddo
      enddo
      endif

      if (ireset.eq.1) then                                             
       ihist=0                                                          
      time=0.
      endif                                                             

      return                                                            
      end                                                               
c                                                                       
