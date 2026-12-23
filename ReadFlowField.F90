!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ReadFlowField.F90                              !
!    CONTAINS: subroutine ReadFlowField                   !
!                                                         !
!    PURPOSE: Read the restart files written by           !
!     WriteFlowField. If the grid has changed the fields  !
!     are interpolated to the new one                     !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ReadFlowField
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,temp
      implicit none
      integer :: ihead(5),u,ios,nk
      real(dp) :: head(5)
!
!     header, on rank 0: grid points, radius, time and stretching, and
!     the height (missing in files of older versions)
!
      ios=0
      if(myid.eq.0) then
        open(newunit=u,file='continua_grid.dat',status='old', &
             action='read',iostat=ios)
        if(ios.eq.0) read(u,*,iostat=ios) ihead(1:3)
        if(ios.eq.0) read(u,*,iostat=ios) head(1),head(2)
        if(ios.eq.0) read(u,*,iostat=ios) ihead(4),head(3)
        if(ios.eq.0) read(u,*,iostat=ios) ihead(5),head(4)
        if(ios.eq.0) then
          read(u,*,iostat=ios) head(5)
          if(ios.ne.0) head(5)=alx3
          ios=0
          close(u)
        else
          write(6,*) 'cannot read the restart header continua_grid.dat'
        endif
      endif
      call MPI_BCAST(ios,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      if(ios.ne.0) call MpiAbort
      call MPI_BCAST(ihead,5,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(head,5,MDP,0,MPI_COMM_WORLD,ierr)
      time=head(2)

      if(myid.eq.0.and.(head(1).ne.rext.or.head(5).ne.alx3)) &
        write(6,*) 'Warning: the restart files are for radius, height ', &
                   head(1),head(5),'; the fields are stretched'

      if(all(ihead(1:3).eq.(/n1,n2,n3/)) &
         .and.ihead(4).eq.istr.and.ihead(5).eq.istr3 &
         .and.(istr.eq.0.or.head(3).eq.str) &
         .and.(istr3.eq.0.or.head(4).eq.str3)) then

!       same grid
        nk=kend-kstart+1
        call ReadOne('continua_dens.h5','dens',temp(:,:,kstart:kend))
        call ReadOne('continua_q1.h5','Vth',qt(:,:,kstart:kend))
        call ReadOne('continua_q2.h5','Vr',qr(:,:,kstart:kend))
        call ReadOne('continua_q3.h5','Vz',qz(:,:,kstart:kend))

      else

        if(myid.eq.0) write(6,*) 'Interpolating to the new grid from', &
                                 ihead(1:3)-1,' cells'
        call InterpolateGrid(1,'continua_q1.h5','Vth',ihead,head,qt)
        call InterpolateGrid(2,'continua_q2.h5','Vr',ihead,head,qr)
        call InterpolateGrid(3,'continua_q3.h5','Vz',ihead,head,qz)
        call InterpolateGrid(4,'continua_dens.h5','dens',ihead,head,temp)

      endif

      if(ireset.eq.1) time=0.d0

      return

      contains

      subroutine ReadOne(filnam,dsetname,var)
      character(*), intent(in) :: filnam,dsetname
      real(dp), intent(inout) :: var(n1,n2,kstart:kend)
      call HdfSlab(.false.,.false.,filnam,dsetname,3,(/n1,n2,nz/), &
                   (/n1,n2,nk/),(/0,0,kstart-1/),n1*n2*nk,var)
      end subroutine ReadOne

      end subroutine ReadFlowField
