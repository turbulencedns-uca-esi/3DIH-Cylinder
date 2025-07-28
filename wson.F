
c***********************************************************************
c***********************************************************************
c                                                                      *
c   ************** WSON ************************                       *
c                                                                      *
c***********************************************************************
      subroutine wson
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: q3,dens
      implicit none
      integer :: ic,jc,kc,kp
      real :: anusin,my_anusin,vol,q3cen,fac2
      real :: deme, my_deme
    
      character*14 filth,filte,filba,filen,filso,filve,filnu,filbaper
      common/names/filth,filte,filba,filen,filso,filve,filnu,filbaper
!m
!     real, allocatable, dimension(:) :: anusin_glo 

!     allocate(anusin_glo(1:numtasks))

      my_anusin=0.d0 
      anusin=0.d0    
      my_deme=0.d0 
      deme=0.d0    
      vol = 1.d0/( pi*r0**2*alx3*dx1*dx2*dx3)

!m      do 11 kc=1,n3m
      do kc=kstart,kend
        kp = kc + 1
!$OMP  PARALLEL DO DEFAULT(SHARED) REDUCTION(+:my_anusin)
!$OMP$ PRIVATE(jc,fac2,ic,q3cen)
        do jc=1,n2m
          fac2 = rm(jc)*g2rm(jc)*g3rm(kc)
          do ic=1,n1m 
            q3cen = (q3(ic,jc,kc)+q3(ic,jc,kp))*0.5d0
            my_anusin=my_anusin+dens(ic,jc,kc)*q3cen*fac2
            my_deme=my_deme+dens(ic,jc,kc)*fac2
cm===================================================            
!$OMP  END PARALLEL DO
      enddo
      enddo
      enddo
      
!     call MPI_GATHER(my_anusin, 1, MDP, anusin_glo, 1, MDP, master,
!    &     MPI_COMM_WORLD,ierr)

      call MPI_REDUCE(my_deme,deme,1, MDP, MPI_SUM, master,
     &     MPI_COMM_WORLD,ierr)
      
      call MPI_REDUCE(my_anusin,anusin,1, MDP, MPI_SUM, master,
     &     MPI_COMM_WORLD,ierr)
cm=================================
      if (myid .eq. master) then
cm================================= 

      anusin= anusin*vol
      deme = deme*vol
      
      write(95,*) time, anusin, deme

cm=================================      
      endif
cm=================================

!     if(allocated(anusin_glo)) deallocate(anusin_glo)
      
      return
      end     
