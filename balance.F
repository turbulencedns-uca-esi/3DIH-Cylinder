      subroutine balance
#ifdef BALANCE
      use mpih
      use param
      use local_arrays,only: q1,q2,q3,dens
      use mpi_param, only: kstart,kend
      use stat_arrays

      implicit none
      integer :: i,j,k
      integer :: imm,ipp,jmm,jpp,kmm,kpp
      real :: famet,usdx1,dissip2
      real :: udx1_c,udx1_m,udx2_c,udx2_m,udx3_c,udx3_m
      real :: h11,h12,h13,h21,h22,h23,h31,h32,h33
      real :: my_dissipth,my_dissipte,nuth,nute,volt,vol
      real :: udx1,udx2,udx3

!EP   LOOPS CAN BE FUSED
c
c     volume
c
        pi = 2.*asin(1.)
        vol = 1./ (2.*pi)

      
       my_dissipth = 0.0d0
       my_dissipte = 0.0d0

        usdx1 = 1./dx1
        famet = usdx1

       do j=1,n2m
          jpp=jpv(j)
          jmm=jmv(j)
          g2rm_t(j)=(rm(jpp)-rm(jmm))*dx2
          g2rm_t2(j)=(rc(jpp)-rc(jmm))*dx2
       end do
       
       do k=1,n3m
          kpp=kpv(k)
          kmm=kmv(k)
          g3rm_t(k)=(zm(kpp)-zm(kmm))*dx3
          g3rm_t2(k)=(zz(kpp)-zz(kmm))*dx3
       end do

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c       Kinetic dissipation rate
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc       	
       
c
c                                   1  |         | 2
c                   dissipation:  ---- | nabla  u|
c                                  Re  |         |
c
      usdx1 = 1./dx1
      famet = usdx1  

       do k=kstart,kend

        kpp=kpv(k)
        kmm=kmv(k)

       udx3_m=dx3/g3rm_t(k)
       udx3_c=dx3/g3rm_t2(k)

!$OMP  PARALLEL DO
!$OMP$ DEFAULT(SHARED)
!$OMP$ FIRSTPRIVATE(vol)
!$OMP$ PRIVATE(i,j,imm,ipp,jmm,jpp)
!$OMP$ PRIVATE(h31,h32,h33,h21,h22,h23,h11,h12,h13)
!$OMP$ PRIVATE(udx1_m,udx2_m,udx1_c,udx2_c)
!$OMP$ PRIVATE(dissip2)
!$OMP$ REDUCTION(+:my_dissipte)
       do j=2,n2m       
        jmm=jmv(j)
        jpp=jpv(j)

        dissip2 = 0.

       udx2_m=dx2/g2rm_t(j)
       udx2_c=dx2/g2rm_t2(j)
       udx1_m=dx1/rm(j)*0.5
        udx1_c=dx1/rc(j)*0.5
        
       do i=1,n1m
       imm= imv(i)
       ipp= ipv(i)

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc       d u_t     d u_t       1  d u_t	   u_r
ccc       -----  ,  -------- ,  -  ----- +  ---- 		h13,h12,h11
ccc        dz        dr 	      r   d_t       r
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


       h11=(q1(ipp,j,k)-q1(imm,j,k))*udx1_m
     %     + q2(i,j,k)*usrc(j)**2
       h12=(q1(i,jpp,k)-q1(i,jmm,k))*udx2_m
       h13=(q1(i,j,kpp)-q1(i,j,kmm))*udx3_m

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc       d u_r     d u_r    1   d u_r     u_t 
ccc       ----- ,  ------- , -  ------- - ------		h23,h22,h21
ccc        dz        dr      r    dt	  r
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

       h21=(q2(ipp,j,k)          -q2(imm,j,k))*usrc(j)*udx1_c
     %     - q1(i,j,k)*usrm(j)
       h22=(q2(i,jpp,k)*usrc(jpp)-q2(i,jmm,k)*usrc(jmm))      *udx2_c
       h23=(q2(i,j,kpp)  -q2(i,j,kmm)    )*usrc(j)*udx3_m

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccc       d u_z	   d u_z     1  d u_z
ccc       -----   , ------- ,  - -------			h33,h32,h31
ccc        dz	    dr       r   dt
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

       h31=(q3(ipp,j,k)-q3(imm,j,k))*udx1_m
       h32=(q3(i,jpp,k)-q3(i,jmm,k))*udx2_m
       h33=(q3(i,j,kpp)-q3(i,j,kmm))*udx3_c

       dissip2 = (2.0*(h11**2+h22**2+h33**2)+
     &         (h21+h12)**2+
     &         (h31+h13)**2+
     &         (h32+h23)**2)*famet + dissip2
       

       end do


#ifdef STATS
       disste(j,k) =  disste(j,k) + dissip2 * vol / ren * pra
#endif
       dissteinst(j,k) =  dissip2 * pra
       
       end do
!$OMP END PARALLEL DO
       end do

        do k=kstart,kend
#ifdef STATS
           disste(2,k) = disste(3,k)
           disste(1,k) = disste(2,k)
#endif
           dissteinst(2,k) = dissteinst(3,k)
           dissteinst(1,k) = dissteinst(2,k)
       end do

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c       Thermal dissipation rate, updated version
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c                                   1  |         | 2
c       temperature dissipation:  ---- | nabla  T|
c                                  Pe  |         |
c
        do k=kstart,kend
          kpp=kpv(k)
          kmm=kmv(k)
          udx3=dx3/g3rm_t(k)

!$OMP  PARALLEL DO
!$OMP$ DEFAULT(SHARED)
!$OMP$ FIRSTPRIVATE(vol)
!$OMP$ SHARED(famet,k,g2rm,g3rm)
!$OMP$ PRIVATE(i,j,imm,ipp,jmm,jpp)
!$OMP$ PRIVATE(udx1,udx2,h31,h32,h33)
!$OMP$ PRIVATE(dissip2)
!$OMP$ REDUCTION(+:my_dissipth)
          do j=1,n2m
          jmm=jmv(j)
          jpp=jpv(j)
          udx1=dx1/rm(j)*0.5
          udx2=dx2/g2rm_t(j)
          dissip2 = 0.

             do i=1,n1m
             imm= imv(i)
             ipp= ipv(i)

            h31=(dens(ipp,j,k)-dens(imm,j,k))*udx1
            h32=(dens(i,jpp,k)-dens(i,jmm,k))*udx2
            h33=(dens(i,j,kpp)-dens(i,j,kmm))*udx3

            dissip2 = dissip2 + (h31*h31 + h32*h32 + h33*h33)*famet

             end do
           my_dissipte = my_dissipte+dissteinst(j,k)
     &            *rm(j)*g2rm(j)*g3rm(k)

           my_dissipth = my_dissipth+dissip2*g2rm(j)*g3rm(k)*rm(j)
                        
#ifdef STATS
           dissth(j,k) =  dissth(j,k) + dissip2 * vol / pec
#endif
           end do
!$OMP  END PARALLEL DO
         end do


       call MPI_REDUCE(my_dissipth,nuth,1,MDP,MPI_SUM,0,MPI_COMM_WORLD,
     &      ierr)
       call MPI_REDUCE(my_dissipte,nute,1,MDP,MPI_SUM,0,MPI_COMM_WORLD,
     &      ierr)
      

      if(myid.eq.0) then
      volt = 1.d0/(pi*alx3*r0**2*dx2*dx3)
      nute = nute*volt + 1
      nuth = nuth*volt 
      open(92,file='nusse3.out',status='unknown',access='sequential',
     & position='append')
      write(92,*) time,nute,nuth
      close(92)
      endif
#endif
      return   
      end
