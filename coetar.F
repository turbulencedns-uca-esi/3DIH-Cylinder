
c************************************************************************
c                                                                       *
c ****************************** subrout coetar  ********************** *
c                                                                       *
c    this subroutine calculates the coefficients for the                *
c    integration in the radial direction with non-uniform coor. trasf.  *
c                                                                       *
c************************************************************************
      subroutine coetar
      use param
      implicit none
      integer :: jm,jc,jp,km,kc,kp
      real:: a22,a22p,a22m
      real:: amjjc,acjjc,apjjc
      real:: a33,a33m,a33p
      real:: ugmm,ugmm2
c
c  ***********  coefficients for q1   inner points
c
c
      do jc=2,n2m-1
      jp=jc+1
      jm=jc-1
      a22=dx2q/g2rm(jc)/rm(jc)
      a22p= +a22*rc(jp)/g2rc(jp)
      a22m= +a22*rc(jc)/g2rc(jc)
      ap1j(jc)=a22p
      am1j(jc)=a22m
      ac1j(jc)=-(a22p+a22m)-1.d0/rm(jc)**2
      end do
c
c    external bound. conditions
c
      jc=n2m
      jp=jc+1
      jm=jc-1
      a22=dx2q/g2rm(jc)/rm(jc)**2
      apjjc=a22*rc(jp)**3/rm(jc)/g2rc(jp)*2.d0
      acjjc=a22*rc(jc)**3/rm(jc)/g2rc(jc)
      amjjc=a22*rc(jc)**3/rm(jm)/g2rc(jc)
       if(inslwr.eq.1) then
        ap1j(jc)=-apjjc
       else
        ap1j(jc)=0.d0
       end if
      ac1j(jc)=-acjjc
      am1j(jc)=amjjc
c
c    internal boundary conditions
c
      jc=1
      jp=jc+1
      a22=dx2q/g2rm(jc)/rm(jc)
      a22p=a22*rc(jp)/g2rc(jp)
      ap1j(jc)=a22p
      ac1j(jc)=-a22p-1.d0/rm(jc)**2
      am1j(jc)=0.d0
c
c  ***********  coefficients for q2   
c
      am2j(1)=0.d0
      ap2j(1)=0.d0
      ac2j(1)=1.d0
      am2j(n2)=0.d0
      ap2j(n2)=0.d0
      ac2j(n2)=1.d0
      do jc=2,n2m
      jm=jc-1
      jp=jc+1
      a22=rc(jc)*dx2q/g2rc(jc)
      a22p=1.d0/(rm(jc)*g2rm(jc))
      a22m=1.d0/(rm(jm)*g2rm(jm))
      ap2j(jc)=a22*a22p
      am2j(jc)=a22*a22m
      ac2j(jc)=-(a22*a22p+a22*a22m)
      end do
c
c  ***********  coefficients for q2  (explicit part)
c
      do jc=3,n2m
         jm=jc-1
         jp=jc+1
         ugmm = dx2q/g2rc(jc)
         a22p=rm(jc)/(rc(jp)*g2rm(jc))
         a22m=rm(jm)/(rc(jm)*g2rm(jm))
         a22= (rm(jc)/g2rm(jc) + rm(jm)/g2rm(jm))/rc(jc)
         ap2je(jc)=a22p*ugmm
         am2je(jc)=a22m*ugmm
         ac2je(jc)=-a22*ugmm  - 1.d0/rc(jc)**2
      end do
c
c
c  ***********  coefficients for q3   inner points
c  *********** are equal to those for dens
c
      do jc=2,n2m-1
       jp=jc+1
       jm=jc-1
       a22=dx2q/g2rm(jc)/rm(jc)
       a22p= +a22*rc(jp)/g2rc(jp)
       a22m= +a22*rc(jc)/g2rc(jc)
       ap3j(jc)=a22p
       am3j(jc)=a22m
       ac3j(jc)=-(a22p+a22m)
       apscj(jc)=a22p
       amscj(jc)=a22m
       acscj(jc)=-(a22p+a22m)
      end do
c     
c    external bound. conditions  q3
c     
      jc=n2m
      jp=jc+1
      jm=jc-1
       ugmm2=dx2q/g2rm(jc)/rm(jc)
       am3j(jc)=rc(jc)/g2rc(jc)*ugmm2
       ap3j(jc)=0.d0
      if(inslwr.eq.1) then
c                 no-slip wall
       ac3j(jc)= - (ugmm2*rc(jc)/g2rc(jc) +
     %              ugmm2*rc(jp)/g2rc(jp)*2.d0 )
      else
c                 dq3/dr=0 has been assumed at the external boundary
       ac3j(jc)= - ugmm2*rc(jc)/g2rc(jc)
      endif
c     
c    external bound. conditions  dens
c     
      a22=dx2q/g2rm(jc)/rm(jc)
      a22p=2.d0*a22*rc(jp)/g2rc(jp)
      a22m= +a22*rc(jc)/g2rc(jc)
      apscj(jc)=0.d0
      amscj(jc)=a22m
      acscj(jc)=-a22m
c     
c    internal boundary conditions   q3
c     
      jc=1
      jp=jc+1
      a22=dx2q/g2rm(jc)/rm(jc)
      a22p= +a22*rc(jp)/g2rc(jp)
      ap3j(jc)=a22p
      am3j(jc)=0.d0
      ac3j(jc)=-a22p
      apscj(jc)=a22p
      amscj(jc)=0.d0
      acscj(jc)=-a22p
c
c
c  ***********  coefficients for q3   for x3 differentation
c  c means centered that is at k location
c
      am3ck(1)=0.d0
      ap3ck(1)=0.d0
      ac3ck(1)=1.d0
      am3ck(n3)=0.d0
      ap3ck(n3)=0.d0
      ac3ck(n3)=1.d0
      do kc=2,n3m
      km=kc-1
      kp=kc+1
      a33=dx3q/g3rc(kc)
      a33p=1.d0/g3rm(kc)
      a33m=1.d0/g3rm(km)
      ap3ck(kc)=a33*a33p
      am3ck(kc)=a33*a33m
      ac3ck(kc)=-(ap3ck(kc)+am3ck(kc))
      enddo
c
c
c  **coefficients for q1, q2 ap3sk,am3sk,ac3sk
c   ap3ssk,am3ssk,ac3ssk, psc   for x3 differentation
c  s means staggered that is at k+1/2 location
c
      do kc=2,n3m-1
      kp=kc+1
      km=kc-1
      a33=dx3q/g3rm(kc)
      a33p= +a33/g3rc(kp)
      a33m= +a33/g3rc(kc)
      ap3sk(kc)=a33p
      am3sk(kc)=a33m
      ac3sk(kc)=-(ap3sk(kc)+am3sk(kc))
      ap3ssk(kc)=ap3sk(kc)
      am3ssk(kc)=am3sk(kc)
      ac3ssk(kc)=ac3sk(kc)
      enddo
c    
c    lower wall  bound. conditions  indicated by inslws
c    differemtiation of sec. derivative at 1+1/2
c    
      kc=1
      kp=kc+1
      a33=dx3q/g3rm(kc)
      a33p= +a33/g3rc(kp)
      a33m= +a33/g3rc(kc)
      ap3sk(kc)=a33p
      am3sk(kc)=0.d0
      ac3sk(kc)=-(a33p+inslws*a33m*2.d0)
      ap3ssk(kc)=ap3sk(kc)
      am3ssk(kc)=am3sk(kc)
      ac3ssk(kc)=-(a33p+a33m*2.d0)
c     ac3ssk(kc)=-(a33p)
c    
c    upper wall  bound. conditions  indicated by inslws
c    differentiation of sec. derivative at n3-1/2
c    
      kc=n3m
      kp=kc+1
      a33=dx3q/g3rm(kc)
      a33p= +a33/g3rc(kp)
      a33m= +a33/g3rc(kc)
      am3sk(kc)=a33m
      ap3sk(kc)=0.d0
      ac3sk(kc)=-(a33m+inslwn*a33p*2.d0)
      ap3ssk(kc)=ap3sk(kc)
      am3ssk(kc)=am3sk(kc)
      ac3ssk(kc)=-(a33m+a33p*2.d0)
c     ac3ssk(kc)=-(a33m)
C
C     write(6,*) ' centred coeff. K '
C     do k=1,n3
C     write(6,*) k, am3ck(k), ac3ck(k), ap3ck(k)
C     end do
C     pause
C     write(6,*) ' staggered coeff. K '
C     do k=1,n3m
C     write(6,*) k, am3sk(k), ac3sk(k), ap3sk(k)
C     end do
C     pause
C     write(6,*) ' staggered coeff. K (2)'
C     do k=1,n3m
C     write(6,*) k, am3ssk(k), ac3ssk(k), ap3ssk(k)
C     end do
C     pause
      return
      end
c

