!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: WriteLogs.F90                                  !
!    CONTAINS: subroutine WriteLogs                       !
!                                                         !
!    PURPOSE: Print the state of the run every tout:      !
!     maximum velocities, CFL number, divergence, and     !
!     mean, maximum and minimum temperature; write the    !
!     maximum velocities to vmax.out                      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine WriteLogs(cflm)
      use param
      use mpih
      implicit none
      real(dp), intent(in) :: cflm

      if(myid.ne.master) return
      write(6,'(a,i9,a,es13.5)') ' ---- step ',ntime,'   time ',time
      write(6,159) vmax,cflm,qqmax,densm,denmax,denmin
  159 format('  max |vth|, |r vr|, |vz|: ',3(es10.3,1x),/, &
             '  CFL ',es10.3,'   max divergence ',es10.3,/, &
             '  temperature mean, max, min: ',3(es13.6,1x))
      write(96,'(4(1x,es22.14))') time,vmax

      return
      end subroutine WriteLogs
