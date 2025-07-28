
c***********************************************************************

c***********************************************************************
      subroutine densmc
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: dens
      implicit none
      integer :: i,j, ic,jc,kc
      real :: my_densm,my_denmax,my_denmin
      real ::  dden,vol,fac2,surf
      real ::  my_dden,my_vol, my_anussupp
      real :: del1,del,deln,del1n,udel1q,udelq,udel1qn,udelqn
      real :: grtlow,grtupp,fcder,fcdern
      real, allocatable, dimension(:) :: dden_glo, vol_glo
      real, allocatable, dimension(:) :: denmax_glo, denmin_glo
      
      allocate(dden_glo(1:numtasks))
      allocate(vol_glo(1:numtasks))
      allocate(denmax_glo(1:numtasks))
      allocate(denmin_glo(1:numtasks))
cm
      dden = 0.0d0
      vol = 0.0d0
c
      densm=0.d0    
      denmax=-10.d0*10.d0
      denmin=10.d0*10.d0
cm============================
      my_dden=0.d0
      my_vol=0.d0
      my_densm=0.d0    
      my_denmax=-100.d0
      my_denmin=100.d0
cm============================      

cm      do 11 kc=1,n3m
      do kc=kstart,kend
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(jc, fac2,ic)
!$OMP$ REDUCTION(max:my_denmax) REDUCTION(+:my_dden,my_vol)
!$OMP$ REDUCTION(min:my_denmin)
        do jc=1,n2m
          fac2 = rm(jc)*g2rm(jc)*g3rm(kc)
          do ic=1,n1m
cm===========================================================           
cm            denmax = max(denmax,dens(ic,jc,kc))
cm            denmin = min(denmin,dens(ic,jc,kc))
C           if(dens(ic,jc,kc).gt.denmax) denmax=dens(ic,jc,kc)
C           if(dens(ic,jc,kc).lt.denmin) denmin=dens(ic,jc,kc)
cm            dden=dden+(dens(ic,jc,kc)*fac2) 
cm            vol=vol+(fac2)
cm===========================================================
            my_denmax = max(my_denmax,dens(ic,jc,kc))
            my_denmin = min(my_denmin,dens(ic,jc,kc))
            my_dden   = my_dden+(dens(ic,jc,kc)*fac2) 
            my_vol    = my_vol+(fac2)
cm============================================================          
!$OMP  END PARALLEL DO
      enddo
      enddo
      enddo
cm

      call MPI_ALLGATHER(my_denmax, 1, MDP, denmax_glo, 1, MDP,
     &     MPI_COMM_WORLD, ierr)
     
      call MPI_ALLGATHER(my_denmin, 1, MDP, denmin_glo, 1, MDP,
     &     MPI_COMM_WORLD, ierr)
     
      call MPI_ALLGATHER(my_dden, 1, MDP, dden_glo, 1, MDP,
     &     MPI_COMM_WORLD, ierr)
     
      call MPI_ALLGATHER(my_vol, 1, MDP, vol_glo, 1, MDP,
     &     MPI_COMM_WORLD, ierr)
     
      denmax = maxval(denmax_glo(1:numtasks))
      denmin = minval(denmin_glo(1:numtasks))
      
      dden = sum(dden_glo(1:numtasks))
      vol  = sum(vol_glo(1:numtasks))
     
      densm=(dden/vol)
  
!m      call MPI_ALLREDUCE(my_denmax, denmax, 1, MDP, MPI_MAX,
!m     &     MPI_COMM_WORLD, ierr)
!m      call MPI_ALLREDUCE(my_denmin, denmin, 1, MDP, MPI_MIN,
!m     &     MPI_COMM_WORLD, ierr)
!m     
!m      call MPI_ALLREDUCE(my_dden, dden, 1, MDP, MPI_SUM,
!m     &     MPI_COMM_WORLD,ierr)
!m     
!m      call MPI_ALLREDUCE(my_vol, vol, 1, MDP, MPI_SUM,
!m     &     MPI_COMM_WORLD, ierr)
cm   
c      write(6,*) 'in densmc densm,densmin,denmax',densm,denmin,denmax
c
c     COMPUTATION OF THE NUSSELT NUMBER AT THE 
c     LOWER AND UPPER WALLS
c

      anusslow = 0.d0
      anussupp = 0.d0
cm      
      my_anussupp = 0.d0
cm      
      del1 = zm(1)-zz(1)
      del  = zm(2)-zz(1)
      udel1q = 1.d0/del1**2
      udelq = 1.d0/del**2
      fcder = 1.d0/(1.d0/del1 - 1.d0/del)
      del1n = -zm(n3m)+zz(n3)
      deln  = -zm(n3m-1)+zz(n3)
      udel1qn = 1.d0/del1n**2
      udelqn = 1.d0/deln**2
      fcdern = 1.d0/(1.d0/del1n - 1.d0/deln)
cm      pi = 2. * asin(1.)
      surf = pi * r0**2
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(j,fac2,i,grtlow,grtupp)
!$OMP$ REDUCTION(+:my_anussupp,anusslow,anussupp)
      do j=1,n2m
        fac2 = rm(j)*g2rm(j)/(dx1*dx2)
        do i=1,n1m
cm=====================================================================
        if(numtasks .gt.1) then
cm=======================================================
          if(myid .eq. 0) then
         
            grtlow = (dens(i,j,1)*udel1q-dens(i,j,2)*udelq
     %              -denbs(i,j)*(udel1q-udelq) )
     %              *fcder
     
            anusslow = anusslow + grtlow*fac2

          endif
cm=========================================================
          if(myid .eq. numtasks-1) then
           
            grtupp = (dens(i,j,n3m)*udel1qn-dens(i,j,n3m-1)*udelqn
     %              -denbn(i,j)*(udel1qn-udelqn) )
     %              *fcdern

            my_anussupp = my_anussupp + grtupp*fac2
cm           anussupp = anussupp + grtupp*fac2
          endif
cm==========================================================
        endif
cm=====================================================================
        if(numtasks .eq.1) then 
        
         grtlow = (dens(i,j,1)*udel1q-dens(i,j,2)*udelq
     %              -denbs(i,j)*(udel1q-udelq) )
     %              *fcder
           grtupp = (dens(i,j,n3m)*udel1qn-dens(i,j,n3m-1)*udelqn
     %              -denbn(i,j)*(udel1qn-udelqn) )
     %              *fcdern
c          grtlow = (9.*dens(i,j,1)-8.*denbs(i,j)-dens(i,j,2))
c    %              *fcder
c          grtupp = (9.*dens(i,j,n3m)-8.*denbn(i,j)-dens(i,j,n3m-1))
c    %              *fcder
           anusslow = anusslow + grtlow*fac2
           anussupp = anussupp + grtupp*fac2
           
        endif
cm======================================================================   
        end do
      end do
!$OMP  END PARALLEL DO
cm=====================================================================
      if(numtasks .gt.1) then 
      
        if (myid .eq. numtasks-1) then     
        CALL MPI_SEND(my_anussupp, 1, MDP, 0, 1, MPI_COMM_WORLD, ierr)
        endif
        
        if (myid .eq. 0) then
        CALL MPI_RECV(anussupp, 1, MDP, numtasks-1, 1,
     &     MPI_COMM_WORLD, status, ierr)
     
        endif
      endif
     
      if (myid .eq. 0) then

      anusslow = -anusslow / surf
      anussupp = anussupp / surf
      

       write(97,546) time, anusslow, anussupp
 546   format(4(1x,e14.6))

      endif
cm=====================================================================      
  
      if(allocated(denmax_glo)) deallocate(denmax_glo)
      if(allocated(denmin_glo)) deallocate(denmin_glo)
      
      if(allocated(dden_glo)) deallocate(dden_glo)
      if(allocated(vol_glo)) deallocate(vol_glo)
       
      
      return         
      end                                                               
