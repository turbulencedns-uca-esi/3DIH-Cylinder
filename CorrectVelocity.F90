!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CorrectVelocity.F90                            !
!    CONTAINS: subroutine CorrectVelocity                 !
!                                                         !
!    PURPOSE: Project the provisional velocity with the   !
!     gradient of dph, so that it becomes divergence free !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CorrectVelocity
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,dq,dph
      implicit none
      integer :: ic,im,jc,jm,kc,km
      real(dp)    :: usurm
!
!  ***********  compute the qt velocity component
!               v1dgf=component 1 of grad(dph)
!
      do kc=kstart,kend
!$OMP PARALLEL DEFAULT(SHARED)
!$OMP DO PRIVATE(ic,im,jc,usurm)
        do jc=1,nr
          usurm = al*dt*dx1*usrm(jc)
          do ic=1,nth
            im=imv(ic)
            qt(ic,jc,kc)=qt(ic,jc,kc)- &
             (dph(ic,jc,kc)-dph(im,jc,kc))*usurm
!
!                      n+1        n
!        QUANTITY     Q    +     Q
!
            dq(ic,jc,kc)=dq(ic,jc,kc)- &
             (dph(ic,jc,kc)-dph(im,jc,kc))*usurm
          end do
        end do
!$OMP END DO NOWAIT
!
!  ***********  compute the qr velocity component
!               v2dgf=component 2 of grad(dph)
!
!$OMP DO PRIVATE(ic,jm,jc,usurm)
        do jc=2,nr
          jm=jc-1
          usurm = al*dt*rc(jc)*udx2c(jc)
          do ic=1,nth
            qr(ic,jc,kc)=qr(ic,jc,kc)- &
             (dph(ic,jc,kc)-dph(ic,jm,kc))*usurm

          end do
          end do
!$OMP END DO NOWAIT

!  ***********  compute the qz velocity component
!               qz is the cartesian component
!               v3dgf=component 3 of grad(dph)
!
        if(kc .ge. 2) then
        km=kc-1
        usurm = al*dt*udx3c(kc)
!$OMP DO PRIVATE(ic,jc)
        do jc=1,nr
          do ic=1,nth
            qz(ic,jc,kc)=qz(ic,jc,kc)- &
             (dph(ic,jc,kc)-dph(ic,jc,km))*usurm
        end do
        end do
!$OMP END DO NOWAIT
        endif

!$OMP END PARALLEL
      enddo
!
!     impermeable lower and upper walls
!
      if(kstart .eq. 1) qz(:,:,1)=0.d0
      if(kend .eq. nz) qz(:,:,n3)=0.d0

      return
      end subroutine CorrectVelocity
