
c
c
c
************************************************************************
c   this subroutine performs the inversion of the q3 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q3
c   are treated implicitly
c       direction x3
c
      subroutine solq3k
      use param
      !use mpih
      use tridiag
      use matrix_transpose
      use mpi_param, only: jstart,jend,kstart,kend
      use local_arrays, only : q3,rhs
      implicit none
      !real, pointer, dimension(:) :: amkl,apkl,ackl
      !real, pointer, dimension(:,:):: fkl
      real, dimension(m3) :: amkl,apkl,ackl, fkl
      integer :: ic,jc,kc
      real :: betadx
      real, allocatable, dimension(:,:,:) :: rhst
cm    dimension amkl(m3),apkl(m3),ackl(m3),fkl(m1,m3)
c  ********* compute the dq3* sweeping in the x3 direction
c
cm=====================================================
      allocate(rhst(1:n1,jstart:jend,1:n3))
     
      call PackZ_UnpackR(n1,n2,n3,rhs,rhst)
  
cm=====================================================  
      betadx=beta*al
c
cm      do jc=1,n2m
      do jc=jstart,jend
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(kc,ic,amkl,apkl,ackl, fkl)
        do ic=1,n1m
          do kc=1,n3 !2,n3m
          if (kc.eq.1) then
            amkl(1)=0.d0
            apkl(1)=0.d0
            ackl(1)=1.d0
            fkl(1)= 0.d0
            
          elseif (kc.ge.2 .and. kc.le.n3m) then 
            amkl(kc)=-am3ck(kc)*betadx
            ackl(kc)=1.d0-ac3ck(kc)*betadx
            apkl(kc)=-ap3ck(kc)*betadx
            fkl(kc) = rhst(ic,jc,kc)
          
          else 
            amkl(n3)=0.d0
            apkl(n3)=0.d0
            ackl(n3)=1.d0
            fkl(n3)= 0.d0
          endif
          enddo
          
          call ntrvb_line(amkl,ackl,apkl,fkl,m3,n3)
        
          do kc=1,n3
cm==================================================          
            rhst(ic,jc,kc)= fkl(kc)
cm==================================================            
          end do
        end do
!$OMP END PARALLEL DO
      end do
c

c
cm=================================================   

      call PackR_UnpackZ(n1,n2,n3,rhst,rhs)
       
      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP$ DEFAULT(SHARED)
!$OMP$ PRIVATE(jc,ic)
      do jc=1,n2m
      do ic=1,n1m
      q3(ic,jc,kc) = q3(ic,jc,kc) + rhs(ic,jc,kc)
      enddo
      enddo
!$OMP  END PARALLEL DO
      enddo
        
      if(allocated(rhst)) deallocate(rhst)
      
cm================================================
c
      return
      end
