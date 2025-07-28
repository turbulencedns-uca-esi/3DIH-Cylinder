
c c
************************************************************************
c
c   this subroutine performs the inversion of the q1 momentum equation
c   by a factored implicit scheme, only the derivatives 11,22,33 of q1
c   are treated implicitly
c       direction x3
c

      subroutine solq1k
      use param
      use mpih
      use tridiag
      use matrix_transpose
      use mpi_param, only: jstart,jend
      use local_arrays, only : q1,dq,rhs
      implicit none
      real, dimension(m3) :: amkl,apkl,ackl,fkl
      integer :: ic,jc,kc, merr
      real :: betadx
      real, allocatable, dimension(:,:,:) :: q1t,dqt,rhst
cm
cm      dimension amkl(m3),apkl(m3),ackl(m3),fkl(m1,m3)
c
c   compute  from dq** sweeping along the x3 periodic direction
c
cm
cm=================================================================
      allocate(q1t(1:n1,jstart:jend,1:n3),stat=merr)
      if(merr.ne.0) then
        if(myid.eq.master) 
     &  write(6,*) 'Failed to allocate q1t(:,:) in subroutine solq1k'
      endif 
      !--------------------------------------------------------------
      allocate(dqt(1:n1,jstart:jend,1:n3))
      if(merr.ne.0) then
        if(myid.eq.master) 
     &  write(6,*) 'Failed to allocate dqt(:,:) in subroutine solq1k'
      endif
      !-------------------------------------------------------------
      allocate(rhst(1:n1,jstart:jend,1:n3))
      if(merr.ne.0) then
        if(myid.eq.master) 
     &  write(6,*) 'Failed to allocate rhst(:,:) in subroutine solq1k'
      endif 
      
      !q1t=0.d0
      !dqt=0.d0
      !rhst=0.d0
      
      call PackZ_UnpackR(n1,n2,n3,q1,q1t)
      
      
      call PackZ_UnpackR(n1,n2,n3,dq,dqt)
      
      
      call PackZ_UnpackR(n1,n2,n3,rhs,rhst)

cm==========================================
cm   
      betadx=beta*al

cm      do jc=1,n2m
      do jc=jstart,jend
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,kc,amkl,apkl,ackl,fkl)
        do ic=1,n1m
          do kc=1,n3m
            amkl(kc)=-am3sk(kc)*betadx
            ackl(kc)=1.d0-ac3sk(kc)*betadx
            apkl(kc)=-ap3sk(kc)*betadx
cm===============================================
cm            iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2m
cm            fkl(ic,kc)=rhs(iadd)
cm===============================================
              fkl(kc)=rhst(ic,jc,kc)
c================================================            
          end do
          
          call ntrvb_line(amkl,ackl,apkl,fkl,m3,n3m)
          
          do kc=1,n3m
cm======================================================
cm            dq(ic,jc,kc)=2.*q1(ic,jc,kc) + fkl(ic,kc)
cm            q1(ic,jc,kc)=q1(ic,jc,kc) + fkl(ic,kc)
cm======================================================          
            dqt(ic,jc,kc)=2.d0*q1t(ic,jc,kc) + fkl(kc)
            q1t(ic,jc,kc)=q1t(ic,jc,kc) + fkl(kc)
cm======================================================            
          end do
        end do
!$OMP END PARALLEL DO

      end do
c
cm===========================================
      call PackR_UnpackZ(n1,n2,n3,q1t,q1)
       
      if(allocated(q1t)) deallocate(q1t)
      
      
      call PackR_UnpackZ(n1,n2,n3,dqt,dq)
       
      if(allocated(dqt)) deallocate(dqt)
            
cm      call PackR_UnpackZ(n1,n2,n3,rhst,rhs) ! This is not necessary!
        
      if(allocated(rhst)) deallocate(rhst)
cm================================================
c
      return
      end
