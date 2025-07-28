
c***********************************************************************
c
c                                                                       
c***********************************************************************
      subroutine divgck(qmax,qtot)
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3
      implicit none
      real    :: qmax,qtot
      integer :: ic,jc,kc,kp,jp,ip
      real    :: dqcap,dvol,my_qmax
      real, allocatable, dimension(:) :: qmax_glo
        
      allocate(qmax_glo(1:numtasks))
       
cm==================
      my_qmax =-100.d0
cm==================                                                                       
      dvol= 1.d0/(dx1*dx2*dx3)
      qtot=0.d0                                                          
      qmax=0.d0                                                          

cm      do 11 kc=1,n3m
      do kc=kstart,kend                                                   
        kp=kc+1
!$OMP  PARALLEL DO DEFAULT(SHARED) REDUCTION(max: my_qmax)
!$OMP$ PRIVATE(jc,jp,ic,ip,dqcap)                    
        do jc=1,n2m
          jp=jc+1
          do ic=1,n1m
             ip=ipv(ic)
              dqcap=((q1(ip,jc,kc)-q1(ic,jc,kc))*dx1
     %              +(q2(ic,jp,kc)-q2(ic,jc,kc))*udx2m(jc))*usrm(jc)
     %              +(q3(ic,jc,kp)-q3(ic,jc,kc))*udx3m(kc)
cm              qmax = max(abs(dqcap),qmax)
cm===========================================
!             my_qmax = max(abs(dqcap),my_qmax)          
!           if(abs(dqcap).gt.resid) then 
!           write(*,*) ic,jc,kc
!     endif
cm===========================================
C            if(abs(dqcap).gt.qmax) then
C               imxq=ic
C               jmxq=jc
C               kmxq=kc
C            endif                             
C            qmax = max(abs(dqcap),qmax)
C            qtot=qtot+dqcap*rm(jc)*g2rm(jc)*g3rm(kc)
      enddo
      enddo
!$OMP  END PARALLEL DO
      enddo
c       
      call MPI_ALLGATHER(my_qmax, 1, MDP,qmax_glo, 1, MDP,
     &     MPI_COMM_WORLD,ierr)
     
      qmax = maxval(qmax_glo(1:numtasks))
      
c
!m      call MPI_ALLREDUCE(my_qmax, qmax, 1, MDP, MPI_MAX,
!m     &     MPI_COMM_WORLD,ierr)
c

      qqmax=qmax
      qtot=qtot*dvol
      
      if(allocated(qmax_glo)) deallocate(qmax_glo)
      
      return     
      end         
