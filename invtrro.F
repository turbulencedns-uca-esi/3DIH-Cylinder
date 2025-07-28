
************************************************************************
c                       SUBROUTINE INVTRRO
c   This subroutine performs the computation of he scalar field.
c   For details see the introduction of INVTR1
c
      subroutine invtrro
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: dens,dq,hro,ruro,rhs
      implicit none
      integer :: ic,jc,kc,km,kp,jp,jpp,jmm,ip,ipp,imm
      real    :: udx1,udx1q
      real    :: dq31,dq32,dq33,dcq3,h31 
      real    :: aap,aac,aam
      real    :: alpec
      real    :: del1,del2, fcder
c
      alpec=al/pec
c
c  compute the rhs of the factored equation
c  everything at i+1/2,j+1/2,k+1/2
c

cm      do 18 kc=2,n3m-1
      do kc=kstart,kend
        if( (kc .ge. 2) .and. (kc .le. n3m-1) ) then
        km=kmv(kc)
        kp=kpv(kc)
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(jp,jpp,jmm,ip,ipp,imm,dq31,dq32,dq33,dcq3,h31)
!$OMP$ PRIVATE(aap,aac,aam,udx1,udx1q,ic,jc)
        do jc=1,n2m
          jmm=jmv(jc)
          jpp=jpv(jc)
          jp=jc+1
          aap=apscj(jc)
          aam=amscj(jc)
          aac=acscj(jc)
          udx1q = dx1q*usrm(jc)**2
          udx1=dx1*usrm(jc)*0.25d0*al
          do ic=1,n1m
            imm=imv(ic)
            ipp=ipv(ic)
            ip=ipp
c
c   11 second derivatives of dens
c
            dq31=(dens(ipp,jc,kc)-2.d0*dens(ic,jc,kc)+dens(imm,jc,kc))
     %           *udx1q
c
c   22 second derivatives of dens
c
            dq32=dens(ic,jpp,kc)*aap+dens(ic,jc,kc)*aac
     %          +dens(ic,jmm,kc)*aam
c
c   33 second derivatives of dens
c
               dq33=dens(ic,jc,kp)*ap3ssk(kc)
     %              +dens(ic,jc,kc)*ac3ssk(kc)
     %              +dens(ic,jc,km)*am3ssk(kc)
c
            dcq3=dq31+dq32+dq33
c
c    right hand side of the density equation
c
c
c            1    d  rho q_t 
c           ---  -----------
c            r    d   t      
c
      h31=(dq(ipp,jc,kc)*(dens(ipp,jc,kc)+dens(ic,jc,kc))-
     %     dq(ic,jc,kc)*(dens(ic,jc,kc)+dens(imm,jc,kc))
     %    )*udx1
c
cm===========================================================
cm            iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2m
c
cm            rhs(iadd)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)
cm     %              +alpec*dcq3-h31)*dt
cm
cm===========================================================
            rhs(ic,jc,kc)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)
     %              +alpec*dcq3-h31)*dt
cm===========================================================
c
c    updating of the non-linear terms
c
            ruro(ic,jc,kc)=hro(ic,jc,kc)
        end do
        end do
!$OMP  END PARALLEL DO
        endif
!m      enddo

c
c
c       LOWER HOT WALL
c
cm
      
      del1 = zm(1)-zz(1)
      del2 = zm(2)-zm(1)
      fcder = 2.d0/(del1*del2*(del1+del2))
!m      kc = 1
        if (kc .eq. 1) then
        kp = kc + 1
!$OMP  PARALLEL DO DEFAULT(SHARED) 
!$OMP$ PRIVATE(jp,jpp,jmm,jc,ic,ipp,imm,aap,aam,aac)
!$OMP$ PRIVATE(udx1q,udx1,dq31,dq32,dq33,dcq3,h31)
            do jc=1,n2m
              jmm=jmv(jc)
              jpp=jpv(jc)
              jp = jc + 1
          aap=apscj(jc)
          aam=amscj(jc)
          aac=acscj(jc)
          udx1q = dx1q*usrm(jc)**2
          udx1=dx1*usrm(jc)*0.25d0*al
      do ic=1,n1m
        imm=imv(ic)
        ipp=ipv(ic)
c
c   11 second derivatives of dens
c
            dq31=(dens(ipp,jc,kc)-2.d0*dens(ic,jc,kc)+dens(imm,jc,kc))
     %           *udx1q*iaxsy
c
c   22 second derivatives of dens
c
            dq32=dens(ic,jpp,kc)*aap+dens(ic,jc,kc)*aac
     %          +dens(ic,jmm,kc)*aam
c
c   33 second derivatives of dens
c
            dq33=(dens(ic,jc,kp)*del1-dens(ic,jc,kc)*(del1+del2)
     %            +denbs(ic,jc)*del2)
     %              *fcder
c
            dcq3=dq31+dq32+dq33
c
c    right hand side of the density equation
c
c
c            1    d  rho q_t 
c           ---  -----------
c            r    d   t      
c
      h31=(dq(ipp,jc,kc)*(dens(ipp,jc,kc)+dens(ic,jc,kc))-
     %     dq(ic,jc,kc)*(dens(ic,jc,kc)+dens(imm,jc,kc))
     %    )*udx1
c
cm=======================================================
cm            iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2m
c
cm            rhs(iadd)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)
cm     %              +alpec*dcq3-h31)*dt
cm=======================================================
            rhs(ic,jc,kc)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)
     %              +alpec*dcq3-h31)*dt
cm=======================================================
c
c    updating of the non-linear terms
c
            ruro(ic,jc,kc)=hro(ic,jc,kc)
c
       end do
       end do
!$OMP  END PARALLEL DO
      endif
c
c       UPPER COLD WALL
c     
cm      csd=4./3.
      del1 = zz(n3)-zm(n3m)
      del2 = zm(n3m)-zm(n3m-1)
      fcder = 2.d0/(del1*del2*(del1+del2))
!m    kc = n3m
      if (kc .eq. n3m) then
        km = kc - 1
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(jp,jpp,jmm,jc,ic,ipp,imm)
!$OMP$ PRIVATE(aap,aam,aac,udx1q,udx1,dq31,dq32,dq33,dcq3,h31)
            do jc=1,n2m
              jmm=jmv(jc)
              jpp=jpv(jc)
              jp = jc + 1
          aap=apscj(jc)
          aam=amscj(jc)
          aac=acscj(jc)
          udx1q = dx1q*usrm(jc)**2
          udx1=dx1*usrm(jc)*0.25d0*al
      do ic=1,n1m
        imm=imv(ic)
        ipp=ipv(ic)
c
c   22 second derivatives of dens
c
            dq32=dens(ic,jpp,kc)*aap+dens(ic,jc,kc)*aac
     %          +dens(ic,jmm,kc)*aam
c
c   11 second derivatives of dens
c
            dq31=(dens(ipp,jc,kc)-2.d0*dens(ic,jc,kc)+dens(imm,jc,kc))
     %           *udx1q*iaxsy
c
c   33 second derivatives of dens
c
            dq33=(dens(ic,jc,km)*del1-dens(ic,jc,kc)*(del1+del2)
     %            +denbn(ic,jc)*del2)
     %              *fcder
c
            dcq3=dq31+dq32+dq33
c
c    right hand side of the density equation
c
c
c            1    d  rho q_t 
c           ---  -----------
c            r    d   t      
c
      h31=(dq(ipp,jc,kc)*(dens(ipp,jc,kc)+dens(ic,jc,kc))-
     %     dq(ic,jc,kc)*(dens(ic,jc,kc)+dens(imm,jc,kc))
     %    )*udx1
c
cm========================================================
cm            iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2m
c
cm            rhs(iadd)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)
cm     %              +alpec*dcq3-h31)*dt
cm========================================================
            rhs(ic,jc,kc)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc)
     %              +alpec*dcq3-h31)*dt
cm========================================================
c
c    updating of the non-linear terms
c
            ruro(ic,jc,kc)=hro(ic,jc,kc)
c
      enddo
      enddo
!$OMP  END PARALLEL DO
        endif
      enddo
c

      call solroi

      call solroj

      call solrok
c

      return
      end
