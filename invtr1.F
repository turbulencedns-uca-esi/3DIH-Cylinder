
************************************************************************
c                       SUBROUTINE INVTR1
c   This subroutine performs the computation of Q~~ for the q1 momentum 
c   equation (azimuthal direction) by a factored implicit scheme.
c   Viscous terms are treated implicitly, nonlinear terms explicitly.
c   
c        ~~     n
c   dQ = Q  -  Q    
c
c         alp dt   
c   bet = -------
c          2 Re
c
c   The first equation in the introduction of THSCHEM then becomes
c   
c                
c              2      [            n         n       n-1   alp       2  n ]
c  (1-bet*nabla ) dQ =[-alp*grad (P ) + gam*H + rho*H   + ----- nabla (Q )]*dt
c                     [                                    Re             ]
c  
c                                                                      3 
c   The left hand side of this equation is then factored at an order dt 
c   as follows
c
c           2           2           2
c  (1 -bet*d_x)*(1-bet*d_r)*(1-bet*d_th) dQ = RHS
c
c           2     2       2
c  Where   d_x,  d_r and d_th  are the discrete differential operators of
c  the viscous terms in the axial, radial nad azimuthal directions
c  respectively. RHS is the righ hand side of the momentum equation as
c  is written above.            
c
      subroutine invtr1
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,dq,pr,ru1,rhs
      implicit none
      integer :: ic,jc,kc,kp,km,jp,jm,ip,im
      real    :: h11,udx1,udx1nl,udx1q,dcq1,dpx11
      real    :: app,acc,amm,d11q1,d22q1,d33q1
      real    :: alre
      REAL  :: tims1i,tims1j,tims0
  

      alre=al/ren
c
c  compute the rhs of the factored equation everything at i,j+1/2,k+1/2
c

cm        do 25 kc=1,n3m
        do kc=kstart,kend
          km=kmv(kc)
          kp=kpv(kc)
!$OMP  PARALLEL DO DEFAULT(SHARED) 
!$OMP$ PRIVATE(jp,jm,ip,im,d11q1,d22q1,d33q1,dcq1,dpx11)
!$OMP$ PRIVATE(h11,udx1,udx1nl,udx1q,app,acc,amm,ic,jc)
          do jc=1,n2m
             udx1=dx1*usrm(jc)*al
             udx1nl = dx1*usrm(jc)*0.25d0*al
             udx1q = dx1q*usrm(jc)**2
             app=ap1j(jc)
             acc=ac1j(jc)
             amm=am1j(jc)
             jp=jpv(jc)
             jm=jmv(jc)
             do ic=1,n1m
                ip=ipv(ic)
                im=imv(ic)
c
c   11 second deriv. of q1(n)
c
                d11q1=(q1(ip,jc,kc)-q1(ic,jc,kc)*2.d0+q1(im,jc,kc))*
     %            udx1q
c
                !if(ns.eq.1) write(21,*)d11q1
c   22 second deriv. of q1(n)
c
               d22q1=q1(ic,jp,kc)*app+q1(ic,jc,kc)*acc+q1(ic,jm,kc)*amm
c
              
c   33 second deriv. of q1(n)
c
               d33q1=q1(ic,jc,kp)*ap3sk(kc)
     %              +q1(ic,jc,kc)*ac3sk(kc)
     %              +q1(ic,jc,km)*am3sk(kc)
c 
              
c   all viscous terms
c
                dcq1 = d11q1 + d22q1 + d33q1
c
c   grad(pr) along 1
c
                dpx11=(pr(ic,jc,kc)-pr(im,jc,kc))*udx1
c
c
c             1   d  q_t q_t 
c            --- -----------  azimuthal non-linear term
c             r   d   t      
c
      h11=( (q1(ip,jc,kc)+q1(ic,jc,kc))*(q1(ip,jc,kc)+q1(ic,jc,kc))
     %     -(q1(im,jc,kc)+q1(ic,jc,kc))*(q1(im,jc,kc)+q1(ic,jc,kc))
     %    )*udx1nl

c
cm=========================================================
cm            iadd=ic+(jc-1)*n1m+(kc-1)*n1m*n2m
c
c   evaluation of RHS
c
cm            rhs(iadd)=(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc)
cm     %                 +alre*dcq1-dpx11-h11)*dt
c
cm=========================================================
            rhs(ic,jc,kc)=(ga*dq(ic,jc,kc)+ro*ru1(ic,jc,kc)
     %                 +alre*dcq1-dpx11-h11)*dt
cm=========================================================
c   updating the nonlinear terms
c
                ru1(ic,jc,kc)=dq(ic,jc,kc)
!$OMP END PARALLEL DO
      enddo
      enddo
      enddo
c
      call solq1i
      call solq1j
      call solq1k
      return
      end
