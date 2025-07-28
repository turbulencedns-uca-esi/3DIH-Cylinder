
************************************************************************
c                       SUBROUTINE INVTR2
c   This subroutine performs the computation of Q~~ for the q2 momentum 
c   equation (radial direction) by a factored implicit scheme.
c   For details see the introduction of INVTR1
c   
c
      subroutine invtr2
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q2,pr,dq,rhs,dph,ru2
      implicit none
      integer :: ic,jc,kc,km,kp,jp,jm,ip,im,insy
      real    :: h21,udx1,udx2,udx1q
      real    :: d11q2,d33q2,dcq2,dpx22,q2s1
      real    :: d22q2
      real    :: aap,aac,aam
      real    :: alre
      
      
cm
      alre=al/ren
c
c
c  compute the rhs of the factored equation
c  everything at i+1/2,j,k+1/2
c
c    points inside the flowfield
c
        do kc= kstart,kend
          km=kmv(kc)
          kp=kpv(kc)
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(h21,udx1,udx2,udx1q,d11q2,d33q2,dcq2,dpx22)
!$OMP$ PRIVATE(jp,jm,ip,im,ic,jc)
          do jc=2,n2m
            jm=jc-1
            jp=jc+1
            udx1q =  dx1q*usrc(jc)**2
            udx2 = rc(jc)*al*udx2c(jc)
            udx1 = dx1*0.25d0*usrc(jc)*al*0.5d0
             do ic=1,n1m
               im=imv(ic)
               ip=ipv(ic)
c
c   11 second derivative of q2
c
            d11q2=(q2(ip,jc,kc)-2.d0*q2(ic,jc,kc)+q2(im,jc,kc))*
     %            udx1q
c
c   33 second derivative of q2
c
               d33q2=q2(ic,jc,kp)*ap3sk(kc)
     %              +q2(ic,jc,kc)*ac3sk(kc)
     %              +q2(ic,jc,km)*am3sk(kc)
c
            dcq2 = d11q2 + d33q2
c
c   component of grad(pr) along 2 direction
c
            dpx22=(pr(ic,jc,kc)-pr(ic,jm,kc))*udx2
c
c
c
c             1   d  q_t q_r 
c            --- -----------
c             r   d   t      
c
      h21=((dq(ip,jc,kc)+dq(ip,jm,kc))
     %     *(q2(ip,jc,kc)+q2(ic,jc,kc))
     %     -(dq(ic,jc,kc)+dq(ic,jm,kc))
     %     *(q2(ic,jc,kc)+q2(im,jc,kc)))*udx1
c
cm===========================================================
cm            iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2
c
cm            rhs(iadd)=(ga*dph(ic,jc,kc)+ro*ru2(ic,jc,kc)
cm     %                    +alre*dcq2-dpx22-h21)*dt
cm===========================================================
            rhs(ic,jc,kc)=(ga*dph(ic,jc,kc)+ro*ru2(ic,jc,kc)
     %                    +alre*dcq2-dpx22-h21)*dt

            !if(myid.eq. 3 .and. ns .eq. 1) write(21,*)rhs(ic,jc,kc)
cm===========================================================
c
            ru2(ic,jc,kc)=dph(ic,jc,kc)
!$OMP  END PARALLEL DO 
      enddo
      enddo
      enddo

c
c   22 second derivative of q2
c
C
C     jc = 2 (axis of symmetry)
C
         jc = 2
         jp = jc + 1
         jm = jc - 1
cm         do kc=1,n3m
         do kc=kstart,kend
         km=kmv(kc)
         kp=kpv(kc)
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(ic,insy,q2s1,d22q2)
         do ic=1,n1m
            insy = isym(ic)
            q2s1 = (q2(ic,jc,kc) - q2(insy,jc,kc))*0.5d0*usrc(jc)
            
            d22q2=(
     %       (q2(ic,jp,kc)*usrc(jp)-q2(ic,jc,kc)*usrc(jc))*rmsg2rm(jc)
     %      -(q2(ic,jc,kc)*usrc(jc)-q2s1             )*rmsg2rm(jm)
     %                 )/g2rc(jc) *dx2q
     %       -q2(ic,jc,kc)*usrc(jc)**2
c
cm===========================================================
cm               iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2
c
cm               rhs(iadd)=rhs(iadd) +alre*d22q2*dt
cm===========================================================
               !if(myid.eq. 3 .and. ns .eq. 1) write(21,*)q2s1, d22q2
               
      !if(myid.eq.3.and. ns.eq.1)write(21,*)rhs(ic,jc,kc),alre*d22q2*dt
               
               rhs(ic,jc,kc)=rhs(ic,jc,kc) +alre*d22q2*dt
            
            !if(myid.eq. 3 .and. ns .eq. 1) write(21,*) rhs(ic,jc,kc)
cm===========================================================               
         end do
!$OMP  END PARALLEL DO 
      end do
C
C     inner points
C

cm         do kc=1,n3m
         do kc=kstart,kend
         km=kmv(kc)
         kp=kpv(kc)
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc,jp,jm,aap,aac,aam,d22q2)
         do jc=3,n2m
            jm=jc-1
            jp=jc+1
            aap=ap2je(jc)
            aac=ac2je(jc)
            aam=am2je(jc)
            do ic=1,n1m
               d22q2=q2(ic,jp,kc)*aap+q2(ic,jc,kc)*aac+q2(ic,jm,kc)*aam
c
cm========================================================
cm               iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2
c
cm               rhs(iadd)=rhs(iadd) +alre*d22q2*dt
cm========================================================
               rhs(ic,jc,kc)=rhs(ic,jc,kc) +alre*d22q2*dt
cm========================================================
            end do
         end do
!$OMP  END PARALLEL DO 
      end do

cm      do kc=1,n3m
      do kc=kstart,kend
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic)
        do ic=1,n1m
cm=========================================        
cm         iaddi=ic+(kc-1)*n1m*n2
cm         iaddf=ic+(n2-1)*n1m+(kc-1)*n1m*n2
cm         rhs(iaddi)=0.
cm         rhs(iaddf)=0.
cm=========================================
         rhs(ic,1,kc)=0.d0
         rhs(ic,n2,kc)=0.d0        
cm=========================================         
         
        end do
!$OMP  END PARALLEL DO 
      end do


   
 
      call solq2i
      
   
      
      call solq2j
      
   
      
      call solq2k
      
cm      filename= "q2_after_solq2k_p3"
        
cm      if(myid.eq. 3 .and. ns .eq. 1)
cm     &  call test_write(n1m+1,n2, kstart, kend, q2 ,filename)
      
     
      return
      end
c
