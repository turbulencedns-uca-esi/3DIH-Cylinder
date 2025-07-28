
c************************************************************************
c                       SUBROUTINE INVTR3
c   This subroutine performs the computation of Q~~ for the q3 momentum 
c   equation (axial direction) by a factored implicit scheme.
c   Viscous terms are treated implicitly, nonlinear terms explicitly.
c   For details see the introduction of INVTR1 
c
      subroutine invtr3
      use param
      !use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: q3,dq,qcap, pr,ru3,rhs
      implicit none
      integer :: ic,jc,kc,km,kp,jp,jpp,jmm,ip,ipp,imm
      real    :: h31,udx1q,udx1,udx3
      real    :: dq31,dq32,dq33,dcq3,dpx33 
      real    :: aap,aac,aam
      real    :: alre
      alre=al/ren
c
c  compute the rhs of the factored equation
c  everything at i+1/2,j+1/2,k
c

      do kc=kstart,kend
        if( kc .ge. 2) then
        km=kmv(kc)
        kp=kc+1
        udx3 = al*udx3c(kc)
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(jp,jpp,jmm,ip,ipp,imm,dq31,dq32,dq33,dcq3,dpx33)
!$OMP$ PRIVATE(h31,aap,aac,aam,udx1q,udx1,ic,jc)
        do jc=1,n2m
          jmm=jmv(jc)
          jpp=jpv(jc)
          jp=jc+1
          aap=ap3j(jc)
          aam=am3j(jc)
          aac=ac3j(jc)
          udx1=dx1*usrm(jc)*0.25d0*al*0.5d0
          udx1q = dx1q*usrm(jc)**2
          do ic=1,n1m
            imm=imv(ic)
            ipp=ipv(ic)
            ip=ipp
c
c   11 second derivatives of q3
c
            dq31=(q3(ipp,jc,kc)-2.d0*q3(ic,jc,kc)+q3(imm,jc,kc))*udx1q
c
c   22 second derivatives of q3
c
            dq32=aam*q3(ic,jmm,kc)+aac*q3(ic,jc,kc)+aap*q3(ic,jpp,kc)
c
c   33 second derivatives of q3
c
            dq33=q3(ic,jc,kp)*ap3ck(kc)
     %          +q3(ic,jc,kc)*ac3ck(kc)
     %          +q3(ic,jc,km)*am3ck(kc)
c
c   viscous terms
c
            dcq3=dq31+dq32+dq33
c
c  component of grad(pr) along x3 direction
c
            dpx33=(pr(ic,jc,kc)-pr(ic,jc,km))*udx3
c
c  right hand side of the momentum equation
c
c
c            1    d  q_x q_t 
c           ---  -----------
c            r    d   t      
c
      h31=((dq(ipp,jc,kc)+dq(ipp,jc,km))
     %        *(q3(ipp,jc,kc)+q3(ic,jc,kc))
     %        -(dq(ic,jc,kc)+dq(ic,jc,km))
     %        *(q3(ic,jc,kc)+q3(imm,jc,kc)))*udx1
c
cm=======================================================
cm            iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2m
c
cm            rhs(iadd)=(ga*qcap(ic,jc,kc)+ro*ru3(ic,jc,kc)
cm     %                    +alre*dcq3-dpx33-h31)*dt
cm=======================================================     
            rhs(ic,jc,kc)=(ga*qcap(ic,jc,kc)+ro*ru3(ic,jc,kc)
     %                    +alre*dcq3-dpx33-h31)*dt 
cm=======================================================
c
c  updating of the non-linear terms
c
            ru3(ic,jc,kc)=qcap(ic,jc,kc)
          enddo
          enddo
!$OMP  END PARALLEL DO
        endif

      if(kc .eq. 1) then
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc)
        do jc=1,n2m
          do ic=1,n1m
            rhs(ic,jc, kstart)=0.0d0
          enddo
        enddo
!$OMP END PARALLEL DO  
      endif
    
      enddo

c

!m      do jc=1,n2m
!m        do ic=1,n1m
cm============================================
cm         iaddi=ic+(jc-1)*n1m
cm         iaddf=ic+(jc-1)*n1m+(n3-1)*n1m*n2m
cm         rhs(iaddi)=0.
cm         rhs(iaddf)=0.
cm===========================================         
!m         if(kstart .eq. 1) rhs(ic,jc, kstart)=0.0d0
cm         if(kend .eq. n3m) rhs(ic,jc, kend+1)=0.0d0 !not necessary
cm===========================================
!m        end do
!m      end do


      !if(myid.eq. 0 .and. ns .eq. 1) write(*,*)rhs
      call solq3i
      call solq3j
      call solq3k
      !if(myid.eq. 0 .and. ns .eq. 1) write(*,*)q3
      return
      end
c
c
