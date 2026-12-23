!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: OpenLogs.F90                                   !
!    CONTAINS: subroutines OpenLogs, CloseLogs            !
!                                                         !
!    PURPOSE: Open and close the log files with the time  !
!     history of the integral quantities (rank 0). They   !
!     are continued on a restart, unless ireset = 1       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine OpenLogs
      use param
      use mpih
      implicit none
      character(len=6) :: pos

      if(myid.ne.master) return
      pos='append'
      if(ireset.eq.1) pos='rewind'

!     written by GlobalQuantities, CalcPlateNu, CalcDissipationNu,
!     CalcStats and WriteLogs
      open(95,file='nusse.out',status='unknown',position=pos)
      open(97,file='nusse2.out',status='unknown',position=pos)
      if(iodiss.eq.1) &
      open(92,file='nusse3.out',status='unknown',position=pos)
      if(iostats.eq.1) &
      open(94,file='rms_vel.out',status='unknown',position=pos)
      open(96,file='vmax.out',status='unknown',position=pos)

      return
      end subroutine OpenLogs

      subroutine CloseLogs
      use param
      use mpih
      implicit none

!     probes and rings, opened in InitSlabDump by the process holding them
      if(ioslices.eq.1) then
        close(44)
        close(45)
        close(46)
        close(47)
      endif
      if(myid.ne.master) return
      close(95)
      close(97)
      if(iodiss.eq.1) close(92)
      if(iostats.eq.1) close(94)
      close(96)

      return
      end subroutine CloseLogs
