
      subroutine tripvmy(ami,aci,api,rrr,n1i,n1f,n2i,n2f,m1,m2)
      implicit none 
c                                                                       
c     vectorized for right hand side and coefficients                   
c                                                                       
cm      dimension fn(m2),p(m2)                                            
cm      dimension ami(m2,m1),aci(m2,m1),api(m2,m1),rrr(m2,m1)
cm      dimension q(m2,m1),s(m2,m1),fei(m2,m1)
cm
      integer :: n1i,n1f,n2i,n2f,m1,m2
      real, pointer, dimension(:,:) :: ami,aci,api,rrr
      real, allocatable, dimension(:,:) :: q,s,fei
      real, allocatable, dimension(:) :: fn,p 
      integer :: ia,ii
      integer :: i,j,l 
      
      if(.not. allocated(fn)) allocate(fn(1:m2))
      if(.not. allocated(p)) allocate(p(1:m2))
      
      if(.not. allocated(q)) allocate(q(1:m2,1:m1))
      if(.not. allocated(s)) allocate(s(1:m2,1:m1))
      if(.not. allocated(fei)) allocate(fei(1:m2,1:m1))
cm
      ia = n1i + 1
      ii = n1i + n1f 
c
c   COEFFICIENTS FOR TRIDIAGONAL INVERSION
c
c
c  THE INVERSION STARTS
c
      do 20 j=n2i,n2f
        q(j,n1i) = -api(j,n1i)/aci(j,n1i) 
        s(j,n1i) = -ami(j,n1i)/aci(j,n1i)
        fn(j) = rrr(j,n1f)
        rrr(j,n1i) = rrr(j,n1i)/aci(j,n1i)
   20 continue                                                          
c                                                                       
c     forward elimination sweep                                         
c                                                                       
      do 10 i=ia,n1f                              
        do 21 j=n2i,n2f                             
          p(j) =1.0d0/( aci(j,i) + ami(j,i)*q(j,i-1))
          q(j,i) = - api(j,i)*p(j)                     
          s(j,i) = - ami(j,i)*s(j,i-1)*p(j)
          rrr(j,i) = ( rrr(j,i) - ami(j,i)*rrr(j,i-1))*p(j)
   21   continue          
   10 continue             
c                                                                       
c     backward pass                                                     
c                                                                       
      do 22 j=n2i,n2f      
        s(j,n1f) = 1.0d0   
        fei(j,n1f) = 0.0d0
   22 continue        
      do 11 l=ia,n1f       
        i = ii - l       
        do 23 j=n2i,n2f   
          s(j,i) = s(j,i) + q(j,i)*s(j,i+1)        
          fei(j,i) = rrr(j,i) + q(j,i)*fei(j,i+1)  
   23   continue                    
   11 continue                     
      do 24 j=n2i,n2f               
        rrr(j,n1f)=(fn(j)-api(j,i)*fei(j,n1i) - 
     %      ami(j,i)*fei(j,n1f-1))/(api(j,i)*s(j,n1i) +
     %      ami(j,i)*s(j,n1f-1)+aci(j,i))          
   24 continue          
c                                                                       
c     backward elimination pass                                         
c                                                                       
      do 12 l=ia,n1f         
        i = ii -l          
        do 25 j=n2i,n2f     
          rrr(j,i) = rrr(j,n1f)*s(j,i) + fei(j,i)  
   25   continue                               
   12 continue
cm   
      if(allocated(fn)) deallocate(fn)
      if(allocated(p)) deallocate(p)
      
      if(allocated(q)) deallocate(q)
      if(allocated(s)) deallocate(s)
      if(allocated(fei)) deallocate(fei)
cm                                
      return                                 
      end                           
