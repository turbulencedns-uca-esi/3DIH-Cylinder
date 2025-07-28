
c***********************************************************************
      subroutine continua
      use mpih
      use param, only: time
      implicit none

      call mpi_write_continua
!     
!     if(myid .eq. master) then
!     write(6,201)time
! 201 format(10x,'At t=',e10.3,' restart file is updated')
!     endif
cm==============================================================
cm      filcnw = './dati/continua.dat'      
cm      open(13,file=filcnw,form='unformatted',status='unknown')
cm       rewind(13)                                                      
cm        write(13)n1,n2,n3
cm        write(13) epsil,lamb,re,time 
cm        write(13) (((dens(i,j,k),i=1,n1),j=1,n2),k=1,n3)
cm        write(13) (((q1(i,j,k),i=1,n1),j=1,n2),k=1,n3)
cm        write(13) (((q2(i,j,k),i=1,n1),j=1,n2),k=1,n3)
cm        write(13) (((q3(i,j,k),i=1,n1),j=1,n2),k=1,n3)
cm      close(13)
cm==============================================================
      return                                                            
      end                                                               
