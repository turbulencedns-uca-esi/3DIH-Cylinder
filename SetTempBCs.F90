!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SetTempBCs.F90                                 !
!    CONTAINS: subroutine SetTempBCs                      !
!                                                         !
!    PURPOSE: Set the wall temperatures: denbs at the     !
!     lower wall, denbn at the upper wall. The side wall  !
!     is adiabatic                                        !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SetTempBCs
      use param
      implicit none
      integer :: i,j
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)
         do j=1,n2
            do i=1,n1
              denbn(i,j)=0.d0
              denbs(i,j)=0.d0
       end do
       end do
!$OMP END PARALLEL DO
      return
      end subroutine SetTempBCs
