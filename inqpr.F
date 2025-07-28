
c***********************************************************************
c                                                                      *
c                       CONDIZIONI INIZIALI                            *
c                                                                      *
c***********************************************************************
      subroutine inqpr
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3,dens
      implicit none
      integer :: i,j,k
                     
cm      do 810 k=1,n3
      do k=kstart-1,kend+1 
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)                
         do j=1,n2             
            do i=1,n1         
              q3(i,j,k)=0.d0
              q2(i,j,k)=0.d0
              q1(i,j,k)=0.d0
!$OMP  END PARALLEL DO
      enddo             
      enddo             
      enddo             
                          
c      call divgck(qmax,qtot)
c     
cc
c.... verificare rand.....
cc

cm       do k=1,n3m 
       do k=kstart,kend 
!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)      
        do j=1,n2m    
          do i=1,n1m
             dens(i,j,k)= denbs(i,j) - (denbs(i,j) - denbn(i,j))
     %                   *zm(k)
     %         + 0.05d0*dsin(2.d0*pi*thetam(i))+0.1
c     %         + rper*rand()
          end do 
        end do
!$OMP  END PARALLEL DO
      end do

      return                                                            
      end                                                               
c
