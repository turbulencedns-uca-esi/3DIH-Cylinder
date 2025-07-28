
c***********************************************************************
      subroutine meshes
      use param
      implicit none
cm    real   pi
cm    pi=2.d0*asin(1.d0)
      if(nsect.eq.0) then
      dx1=2.d0*pi/real(n1m)                                              
       else
      dx1=2.d0*pi/(real(n1m)*real(lamb))
       endif
      dx2=1.d0/real(n2m)
      dx3=1.d0/real(n3m)                                               
cm      write(6,*)'dx1, dx2, dx3  ',dx1,dx2,dx3                           
      dx1=1.d0/dx1
      dx2=1.d0/dx2
      dx3=1.d0/dx3
      dx1q=dx1*dx1                                                      
      dx2q=dx2*dx2                                                      
      dx3q=dx3*dx3                                                      
      return                                                            
      end                                                               
