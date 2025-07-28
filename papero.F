c     this code is made for simulating three-dimensional flows in polar
c     ( cilindrical ) coordinates.
c     boundary condition are slip-walls ( =0 ) or non-slip wall ( =1)       
c     in the radial and the vertical direction.                  
c                                                                       
c     this code allows , by changing suitable indices , to introduce
c     the buoiancy term ( ibuo=1 ) the coriolis terms ( icorio=1 )
c     and to consider the transport of a scalar ( isca=1 )
c     if the scalar is passiv, the term for the centrifug force can
c     be included in the pressure so the index ifugo can be set =0,
c     otherwise it has to be set =1 (if the scalar is not a passiv one)
c
c      navier-stokes equations are solved by a fractional step method   
c     ( Kim and Moin ) with the pressure in the first step.              
c            
c     The time advancement of the solution is obtained by a
c     Runge-Kutta 3rd order low storage scheme (Wray) or a 2nd   
c     order Adams-Bashfort scheme.                                      
c
c     The Poisson  equation for the pressure is solved directly                
c     introducing FFT in the azimutal and vertical direction.
c     Because of the presence of the walls in the vertical direction
c     the cosFFT in that direction is required
c                                                                       
c                 Roberto Verzicco and Paolo Orlandi                       
c                 dipartimento di meccanica ed aeronautica              
c                 universita' la sapienza di roma                 
c                                                                       
c                                                                       
c                                                                       
c     All variables are calculated in a staggered grid:
c   
c        Instead of velocities, "flux" variables are introduced to avoid
c        the singularity for r=0
c        q1=vtheta, q2= r*vr, q3= vz       
c
c        dq1,dq2,dq3 : velocity correction                              
c
c        qcap :divergence of the  non free divergent velocity field    
c
c        non linear terms:
c
c        ru1, ru2, ru3, ruro : old step      
c        h1,h2,h3, hro : new step           
c        dens : density
c        pr : pressure                                                  
c        dph : pressure correction                                      
c       pressure solver is in the package press.f                      
c       non linear terms are calculated in hdnl routines                
c       the invertions of momentum equations is performed in invtr      
c       routines                                             
c 
*======================================================================
*     MPI parallelization by Mohammad Emran, TU Ilmenau, Germnay.
*======================================================================                                                                     
      program papero
      use param
      use mpih
      use mpi_param
      implicit none
      character(len=4) :: dummy
      integer :: n,ns
      real(8) :: ts,te
      INTEGER :: nt
      
      !--------------------
      !CALL OMP_SET_NUM_THREADS(OMP_NUM_THREADS)
      
      call MPI_INIT(ierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD, numtasks, ierr)
      
      nt =0
!$OMP PARALLEL PRIVATE(TID) REDUCTION(+:nt)
      nt = nt+1
!$OMP END PARALLEL

      if (myid .eq. 1)write(6,*) 'MPI tasks=', numtasks
      if (myid .eq. 1)write(6,*) 'OMP thraeds per task=', nt
      if (myid .eq. 1)write(6,*) 'No. of processors=', nt*numtasks
      
c*******************************************************
c******* Read input file bou.in by all processes********
c*******************************************************
c
      open(unit=15,file='bou.in',status='old')
        read(15,301) dummy
        read(15,*) n1,n2,n3,nsst,nwrit,nread
        read(15,301) dummy
        read(15,*) n1p,n2p,n3p
        read(15,301) dummy
        read(15,*) ntst,tprint,tpin,tmax,ireset
        read(15,301) dummy
        read(15,*) alx3,istr3,str3
        read(15,301) dummy
        read(15,*)rext,istr,str
        read(15,301) dummy
        read(15,*) ray,ri,usek,pra,dt,resid,cflmax
        read(15,301) dummy
        read(15,*) inslws,inslwn,inslwr,ifugo,icorio,ibuo,isca
        read(15,301) dummy           
        read(15,*) tsta,starea
        read(15,301) dummy         
        read(15,*) idtv,dtmax,cfllim  
        read(15,301) dummy           
        read(15,*) nson
        read(15,301) dummy           
        read(15,*) tframe,factor
301     format(a4)                
      close(15)
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
cm============================================
cm************ End of input file**************
cm============================================
      if( n1>m1 ) then
        if(myid.eq.0) then
          write(6,*) 'Error: n1 must be <= m1'
          write(6,*) 'For optimum memory, set: n1 = m1'
          write(6,*) 'Check m1 in the beginning of param.f'
          write(6,*) 'Check n1 in the beginning of bou.in'
        endif
        
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      
      if( n2>m2 ) then
        if(myid.eq.0) then
          write(6,*) 'Error: n2 must be <= m2'
          write(6,*) 'For optimum memory, set: n2 = m2'
          write(6,*) 'Check m2 in the beginning of param.f'
          write(6,*) 'Check n2 in the beginning of bou.in'
        endif
        
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      
      if( n3>m3 ) then
        if(myid.eq.0) then
          write(6,*) 'Error: n3 must be <= m3'
          write(6,*) 'For optimum memory, set: n3 = m3'
          write(6,*) 'Check m3 in the beginning of param.f'
          write(6,*) 'Check n3 in the beginning of bou.in'
        endif
        
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
cm============================================
      r0 = rext
      rint = 0.d0
cm============================================     
cm      if(nson.ne.0) then
cm      open(unit=15,file='sonda.in',status='old')
cm        do i = 1,nson
cm          read(15,*) (coson(i,j),j=1,3)
cm        end do
cm      close(15)
cm      end if
cm===========================================     
c
c     DEFINITIONS FOR THE NATURAL CONVECTION
c
      ren = dsqrt(ray/pra)
      pec = dsqrt(pra*ray)
      usros = usek/ren
c                                                                       
c
cm==========================================
      call openfi
cm==========================================    
!     if (myid .eq. master) call openfi
cm==========================================
c
      pi=2.d0*dasin(1.d0) 
      n1m=n1-1                                                          
      if(n1.eq.1) n1m = 1
      n2m=n2-1                                                          
      n3m=n3-1
cm======================                                                         
cm      n3mh=n3m/2+1 
cm======================                                                          
      if(n1m.eq.1) then
        iaxsy=0
      else
        iaxsy=1
      endif
c
cm====================================================
      if(myid .eq. master) then
cm====================================================                                                                             
      write(6,112)2.d0*r0/alx3
  112 format(//,20x,'R A Y B E N ',//,10x,
     % 'Cilindro a rapporto d''aspetto:  D/H = ',f4.2)
      write(6,202) ray,pra
  202 format(/,5x,'Parametri: ',' Ray=',e10.3,' Pra= ',e10.3)
      if(idtv.eq.1) then
         write(6,204) cflmax
  204 format(/,5x,'calcolo effettuato con dt variabile e cfl= ',
     % e11.4,/ )            
      else 
         write(6,205) dtmax,cfllim
  205 format(/,5x,'calcolo effettuato con dt= ',e11.4,' e cflmax=',
     %  e11.4,/ )            
      endif
cm====================================================    
      endif
cm====================================================      
c                                                                       
c     assign coefficients for time marching schemes                     
c
      if(nsst.gt.1) then   
        gam(1)=8.d0/15.d0
        gam(2)=5.d0/12.d0
        gam(3)=3.d0/4.d0
        rom(1)=0.d0
        rom(2)=-17.d0/60.d0
        rom(3)=-5.d0/12.d0
cm======================================================
        if(myid .eq. master) then        
        write(6,100) (gam(n),n=1,nsst),(rom(n),n=1,nsst)
  100   format(/,5x,'The time scheme is a III order Runge-Kutta'
     %  ,4x,'gam= ',3f8.3,4x,'ro= ',3f8.3)
        endif
cm======================================================
      else                                                              
        gam(1)=1.5d0
        gam(2)=0.d0
        gam(3)=0.d0
        rom(1)=-0.5d0
        rom(2)=0.d0
        rom(3)=0.d0
cm======================================================
        if(myid .eq. master) then        
        write(6,110) gam(1),rom(1)
  110   format(/,5x,'The time scheme is the Adams-Bashfort',4x,
     %   'gam= ',f8.3,4x,'ro= ',f8.3)
     
        endif
cm======================================================                                 
      endif                                                             
      do 10 ns=1,nsst
        alm(ns)=(gam(ns)+rom(ns))
   10 continue

cm======================================================
      call mpi_workdistribution
      
      call mem_alloc

cm======================================================

c
c     the solution of the problem starts
c
cm======================================================

      ts=MPI_Wtime()     

      call gcurv
      
      te=MPI_Wtime()
      
      if(myid .eq.0) then
        open(27,file="Total_time.out")
        write(27,*)"Total simulation time in sec.: ", te-ts
        close(27)
      endif
cm======================================================                                                        
c
c
cm      !tot_time(2)=timef()  
cm      write(6,*) ' Total Time (all simulation) ='
cm     &             ,(tot_time(2)-tot_time(1))*0.001
c
c
cm==================================================
      call closefi
      
      call mem_dealloc
      
      call MPI_FINALIZE(ierr)
cm==================================================

      stop                                                              
      end                                                               
c                                                                       
c 
c
c       

c                                                                                       
