!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: StatRoutines.F90                               !
!    CONTAINS: subroutines InitStats, CalcStats,          !
!     WriteStats, StatFields                              !
!                                                         !
!    PURPOSE: Statistics on the (r,z) plane: averages in  !
!     theta, accumulated in time. Also the rms velocities !
!     over the volume (rms_vel.out)                       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     stafield_data.h5 holds sums over the samples, at the cell centres;
!     the number of samples is averaging_time in stafield_master.h5.
!     The *_rms fields are sums of squares (of the total value, not of the
!     fluctuation): rms = sqrt(X_rms/N - (X_mean/N)^2)

!     Continue the statistics of a previous run (staread = 1); otherwise
!     they start from zero (InitArrays)

      subroutine InitStats
      use param
      use mpih
      use stat_arrays
      implicit none

      if(starea.ne.1) return
      call StatFields(.false.)
      if(myid.eq.0) call HdfReadInt('stafield_master.h5', &
                                    'averaging_time',timeint_cdsp)
      call MPI_BCAST(timeint_cdsp,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine InitStats

!==============================================================================
!     Add one sample

      subroutine CalcStats
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,temp
      use stat_arrays
      implicit none
      real(dp) :: my_rms(3),rms(3),s1,s2,s3
      real(dp) :: lvol,usnth,volt,fac,vt,vr,vz,tt
      integer :: i,j,k

      timeint_cdsp=timeint_cdsp+1
      usnth=1.d0/real(nth,dp)
      s1=0.d0
      s2=0.d0
      s3=0.d0

!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j,k,lvol,vt,vr,vz,tt) &
!$OMP& REDUCTION(+:s1,s2,s3)
      do k=kstart,kend
        do j=1,nr
          lvol=rm(j)*g2rm(j)*g3rm(k)
          do i=1,nth
!           velocities at the centre in r and z; v_theta stays at its
!           theta face, which makes no difference to a theta average
            vt=qt(i,j,k)
            vr=(qr(i,j,k)+qr(i,j+1,k))*0.5d0*usrm(j)
            vz=(qz(i,j,k)+qz(i,j,k+1))*0.5d0
            tt=temp(i,j,k)
            q1_me(j,k)=q1_me(j,k)+vt*usnth
            q2_me(j,k)=q2_me(j,k)+vr*usnth
            q3_me(j,k)=q3_me(j,k)+vz*usnth
            dens_me(j,k)=dens_me(j,k)+tt*usnth
            q1_rms(j,k)=q1_rms(j,k)+vt**2*usnth
            q2_rms(j,k)=q2_rms(j,k)+vr**2*usnth
            q3_rms(j,k)=q3_rms(j,k)+vz**2*usnth
            dens_rms(j,k)=dens_rms(j,k)+tt**2*usnth
            densq3_me(j,k)=densq3_me(j,k)+tt*vz*usnth
            s1=s1+lvol*vt**2
            s2=s2+lvol*vr**2
            s3=s3+lvol*vz**2
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO
!
!     rms_vel.out: time, rms of v_theta, v_r, v_z and of the modulus, as
!     Reynolds numbers (times sqrt(Ra/Pr))
!
      my_rms=(/ s1,s2,s3 /)
      call MPI_REDUCE(my_rms,rms,3,MDP,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      if(myid.eq.0) then
        volt=1.d0/(pi*r0**2*alx3*dx1*dx2*dx3)
        fac=dsqrt(ray/pra)
        write(94,'(5(1x,es22.14))') time,dsqrt(rms*volt)*fac, &
                                    dsqrt(sum(rms)*volt)*fac
      endif

      return
      end subroutine CalcStats

!==============================================================================
!     Write the accumulated fields, and the grid and parameters

      subroutine WriteStats
      use param
      use mpih
      use stat_arrays
      implicit none
      character(len=18), parameter :: fnam='stafield_master.h5'

      call StatFields(.true.)
      if(myid.eq.0) then
        call HdfCreateFile(fnam)
        call HdfWriteInt(fnam,'averaging_time',timeint_cdsp)
        call HdfWriteScalar(fnam,'Ra',ray)
        call HdfWriteScalar(fnam,'Pr',pra)
        call HdfWriteReal1D(fnam,'R_cordin',nr,0,rm(1:nr))
        call HdfWriteReal1D(fnam,'Z_cordin',nz,0,zm(1:nz))
      endif
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)

      return
      end subroutine WriteStats

!==============================================================================
!     Write (lwrite=.true.) or read all fields of stafield_data.h5

      subroutine StatFields(lwrite)
      use param
      use mpi_param, only: kstart,kend
      use stat_arrays
      implicit none
      logical, intent(in) :: lwrite

      call OneField(lwrite,'Vth_mean',q1_me)
      call OneField(.false.,'Vr_mean',q2_me)
      call OneField(.false.,'Vz_mean',q3_me)
      call OneField(.false.,'dens_mean',dens_me)
      call OneField(.false.,'Vth_rms',q1_rms)
      call OneField(.false.,'Vr_rms',q2_rms)
      call OneField(.false.,'Vz_rms',q3_rms)
      call OneField(.false.,'dens_rms',dens_rms)
      call OneField(.false.,'kindiss_mean',disste)
      call OneField(.false.,'thediss_mean',dissth)
      call OneField(.false.,'densq3_mean',densq3_me)

      contains

!     the first field creates the file
      subroutine OneField(newfile,dsetname,var)
      logical, intent(in) :: newfile
      character(*), intent(in) :: dsetname
      real(dp), intent(inout) :: var(nr,kstart:kend)
      integer :: nk
      nk=kend-kstart+1
      call HdfSlab(lwrite,newfile,'stafield_data.h5',dsetname,2, &
                   (/nr,nz/),(/nr,nk/),(/0,kstart-1/),nr*nk,var)
      end subroutine OneField

      end subroutine StatFields
