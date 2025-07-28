
c
************************************************************************
c   this subroutine performs the inversion of the q2 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q2
c   are treated implicitly
c   in the first part the rhs is calculated
c        direction x3
c
      subroutine solq2k
      use param
      !use mpih
      use tridiag
      use matrix_transpose
      use mpi_param, only: jstart,jend,kstart,kend
      use local_arrays, only : q2,rhs
      implicit none
      !real, pointer, dimension(:) :: amkl,apkl,ackl
      !real, pointer, dimension(:,:):: fkl
      real, dimension(m3) :: amkl,apkl,ackl,fkl
      
      integer :: ic,jc,kc
      real :: betadx
      real, allocatable, dimension(:,:,:) :: rhst
cm      dimension amkl(m3),apkl(m3),ackl(m3),fkl(m1,m3)
c
c  ************ compute dq2 sweeping along the x3 direction
c               periodic
c
cm=====================================================
      allocate(rhst(1:n1,jstart:jend,1:n3))
    
      call PackZ_UnpackR(n1,n2,n3,rhs,rhst)
 
cm=====================================================

      betadx=beta*al

cm      do jc=2,n2m
      do jc=jstart,jend
        if (jc .ge. 2) then
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(kc,ic,amkl,apkl,ackl,fkl)
        do ic=1,n1m
          do kc=1,n3m
            amkl(kc)=-am3sk(kc)*betadx
            ackl(kc)=1.d0-ac3sk(kc)*betadx
            apkl(kc)=-ap3sk(kc)*betadx

            fkl(kc)=rhst(ic,jc,kc)
           
          end do
          
          call ntrvb_line(amkl,ackl,apkl,fkl,m3,n3m)
          
          do kc=1,n3m
cm==================================================          
            rhst(ic,jc,kc)= fkl(kc)
cm==================================================            
          end do
          
        end do       
!$OMP END PARALLEL DO        
        endif
      end do
c
cm=================================================
c*
      call PackR_UnpackZ(n1,n2,n3,rhst,rhs)
       
      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP$ DEFAULT(SHARED)
!$OMP$ PRIVATE(ic,jc)
      do jc=1,n2m
      do ic=1,n1m
      q2(ic,jc,kc) = q2(ic,jc,kc) + rhs(ic,jc,kc)
      enddo
      enddo
!$OMP  END PARALLEL DO
      enddo
        
      if(allocated(rhst)) deallocate(rhst)
      
cm=================================================
c
      return
      end
