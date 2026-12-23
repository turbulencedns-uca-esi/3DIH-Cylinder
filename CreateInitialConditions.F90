!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CreateInitialConditions.F90                    !
!    CONTAINS: subroutine CreateInitialConditions         !
!                                                         !
!    PURPOSE: Set the velocity and temperature of a new   !
!     run (nread = 0)                                     !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CreateInitialConditions
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,temp
      implicit none
      integer :: i,j,k

      do k=kstart-1,kend+1
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)
         do j=1,n2
            do i=1,n1
              qz(i,j,k)=0.d0
              qr(i,j,k)=0.d0
              qt(i,j,k)=0.d0
      enddo
      enddo
!$OMP END PARALLEL DO
      enddo

!
!     linear profile between the walls, plus 0.1 and a perturbation
!     that is not periodic in theta, so that it excites all modes
!

       do k=kstart,kend
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)
        do j=1,nr
          do i=1,nth
             temp(i,j,k)= denbs(i,j) - (denbs(i,j) - denbn(i,j)) &
                          *zm(k) &
                + 0.05d0*dsin(2.d0*pi*thetam(i))+0.1d0
          end do
        end do
!$OMP END PARALLEL DO
      end do

      return
      end subroutine CreateInitialConditions
