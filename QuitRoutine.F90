!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: QuitRoutine.F90                                !
!    CONTAINS: subroutine QuitRoutine                     !
!                                                         !
!    PURPOSE: Report why the run ends. After a normal end !
!     write the restart files and statistics; after an    !
!     error leave the old ones untouched and stop with a  !
!     non-zero exit code                                  !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine QuitRoutine(tin,dmax,errorcode)
      use param
      use mpih
      implicit none
      real(dp), intent(inout) :: tin(3)
      real(dp), intent(in) :: dmax
      integer, intent(in) :: errorcode
      logical :: normalexit
      integer :: u

      normalexit = errorcode.eq.333.or.errorcode.eq.334.or. &
                   errorcode.eq.555

      tin(3) = MPI_WTIME()
      if(myid.eq.master) then
        select case(errorcode)
        case(165)
          write(6,*) 'cfl too large for the fixed time step'
        case(166)
          write(6,*) 'dt too small, DT = ',dt
        case(169)
          write(6,*) 'too large local residue for mass conservation: ', &
                     dmax,', limit ',resid
        case(266)
          write(6,*) 'velocities diverged: ',vmax
        case(333)
          write(6,*) 'time greater than tmax'
        case(334)
          write(6,*) 'walltime greater than walltimemax'
        case default
          write(6,*) 'maximum number of time steps reached'
        end select
      endif

      if(normalexit) then
        call WriteFlowField
        if(iostats.eq.1) call WriteStats
        if(myid.eq.master) then
          write(6,*) 'restart files and statistics written'
          write(6,*) 'Total Iteration Time = ',tin(3)-tin(2),' sec.'
          open(newunit=u,file='Total_time.out')
          write(u,*) 'Total simulation time in sec.: ',tin(3)-tin(1)
          close(u)
        endif
      endif

      call CloseLogs
      if(.not.normalexit) call MpiAbort

      call dfftw_destroy_plan(fwd_plan)
      call dfftw_destroy_plan(bck_plan)
      call HdfClose
      call DeallocateArrays
      call MPI_FINALIZE(ierr)

      return
      end subroutine QuitRoutine
