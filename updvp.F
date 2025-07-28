
c***********************************************************************
c
c     this subroutine calculates the solenoidal vel field.
c       q(n+1)=qhat-grad(dph)*dt ,  pr=dph
c    third order runge-kutta is used.
c
      subroutine updvp
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3,dq,dph
      implicit none
      integer :: ic,im,jc,jm,kc,km
      real    :: usurm
c
c  ***********  compute the q1 velocity component
c               v1dgf=component 1 of grad(dph)
c
cm      do 1 kc=1,n3m
      do kc=kstart,kend
!$OMP PARALLEL DEFAULT(SHARED) 
!$OMP DO PRIVATE(ic,im,jc,usurm)
        do jc=1,n2m
          usurm = al*dt*dx1*usrm(jc)
          do ic=1,n1m
            im=imv(ic)
            q1(ic,jc,kc)=q1(ic,jc,kc)-
     %      (dph(ic,jc,kc)-dph(im,jc,kc))*usurm
c
c                      n+1        n
c        QUANTITY     Q    +     Q
c
            dq(ic,jc,kc)=dq(ic,jc,kc)-
     %      (dph(ic,jc,kc)-dph(im,jc,kc))*usurm
          end do
        end do
!$OMP END DO NOWAIT
!m      enddo
c
c
c  ***********  compute the q2 velocity component
c               v2dgf=component 2 of grad(dph)
c

cm      do 2 kc=1,n3m
!m      do 2 kc=kstart,kend
!$OMP DO PRIVATE(ic,jm,jc,usurm)
        do jc=2,n2m
          jm=jc-1
          usurm = al*dt*rc(jc)*udx2c(jc)
          do ic=1,n1m
            q2(ic,jc,kc)=q2(ic,jc,kc)-
     %      (dph(ic,jc,kc)-dph(ic,jm,kc))*usurm

          end do
          end do
!$OMP END DO NOWAIT

!cm    do 21 kc=1,n3m
!m      do 21 kc=kstart,kend
!m        do 21 ic=1,n1m
!m          q2(ic,1,kc)=0.d0
!m          q2(ic,n2,kc)=0.d0
!m   21 continue
c
c  ***********  compute the q3 velocity component
c               q3 is the cartesian component
c               v3dgf=component 3 of grad(dph)
c

cm      do 5 kc=2,n3m
!m      do kc=kstart,kend
        if(kc .ge. 2) then
        km=kc-1
        usurm = al*dt*udx3c(kc)
!$OMP DO PRIVATE(ic,jc)        
        do jc=1,n2m
          do ic=1,n1m
            q3(ic,jc,kc)=q3(ic,jc,kc)-
     %      (dph(ic,jc,kc)-dph(ic,jc,km))*usurm
        end do
        end do
!$OMP END DO NOWAIT
        endif
        
      if(kstart .eq. 1) q3(:,:,kstart) =0.0d0
      if(kend .eq. n3m) q3(:,:,kend+1) =0.0d0
        
!$OMP  END PARALLEL 
      enddo
c
cm============================================
cm      do 210 jc=1,n2m
cm        do 210 ic=1,n1m
cm          q3(ic,jc,1)=0.d0
cm          q3(ic,jc,n3)=0.d0
cm  210 continue
cm===========================================  
!m      if(kstart .eq. 1) q3(:,:,kstart) =0.0d0
!m      if(kend .eq. n3m) q3(:,:,kend+1) =0.0d0
cm===========================================
      return
      end
c
c
