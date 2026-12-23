!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: WriteFlowField.F90                             !
!    CONTAINS: subroutine WriteFlowField                  !
!                                                         !
!    PURPOSE: Write the restart files: continua_q1.h5     !
!     (v_theta), continua_q2.h5 (r*v_r), continua_q3.h5   !
!     (v_z), continua_dens.h5 (temperature) and           !
!     continua_grid.dat (grid and time)                   !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine WriteFlowField
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,temp
      implicit none
      integer :: u

      call WriteOne('continua_dens.h5','dens',temp(:,:,kstart:kend))
      call WriteOne('continua_q1.h5','Vth',qt(:,:,kstart:kend))
      call WriteOne('continua_q2.h5','Vr',qr(:,:,kstart:kend))
      call WriteOne('continua_q3.h5','Vz',qz(:,:,kstart:kend))

      if(myid.eq.0) then
        open(newunit=u,file='continua_grid.dat',status='unknown')
        write(u,*) n1,n2,n3
        write(u,*) rext,time
        write(u,*) istr,str
        write(u,*) istr3,str3
        write(u,*) alx3
        close(u)
      endif
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)

      return

      contains

      subroutine WriteOne(filnam,dsetname,var)
      character(*), intent(in) :: filnam,dsetname
      real(dp), intent(inout) :: var(n1,n2,kstart:kend)
      integer :: nk
      nk=kend-kstart+1
      call HdfSlab(.true.,.true.,filnam,dsetname,3,(/n1,n2,nz/), &
                   (/n1,n2,nk/),(/0,0,kstart-1/),n1*n2*nk,var)
      end subroutine WriteOne

      end subroutine WriteFlowField
