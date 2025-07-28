c
************************************************************************
c
c           SUBROUTINE  TSCHEM
c
c   This subroutine manages the whole integration scheme.
c   The following equations are solved:          
c   
c    ~~     n
c   Q  -  Q                n         n       n-1   alp       2  ~~   n 
c  --------- = -alp*grad (P ) + gam*H + rho*H   + ----- nabla ( Q + Q )
c    d t                                          2 Re
c
c          i                           i               i
c   where H  are the nonlinear terms, P  the pressure Q  the velocities
c       ~~
c   and Q  the provisional non solenoidal velocity field.
c   The superscripts (~~, n, n-1) indicate the time step level. 
c                        n
c   The nonlinear terms H  are computed in the routines HDNL*, while
c   in the routines INVTR* are computed the remaining terms, updated
c   the non linear terms and inverted the equation to find the provisional
c   field at the new time step.
c       ~~
c   The Q  velocity field is projected onto a solenoidal field by a 
c   scalar Phi computed through the equation
c
c                         2            1          ~~
c                    nabla (Phi ) =  ------ div ( Q  )
c                                    alp dt
c
c   The right hand side of this equation is computed in the routine
c   DIVG, while the equation is solved in PHCALC.
c
c   In the routine UPDVP the solenoidal velocity field at the new time
c   step is then computed through
c
c                n+1  ~~
c               Q   = Q  - alt*dt grad (Phi)
c
c   Finally in the routine PRCALC is updated the pressure field
c
c                n+1   n        alp dt      2
c               P   = P + Phi - ------ nabla (Phi)
c                                2 Re
c
c   When the scalar field is computed (density, concentration,
c   temperature) the routines HDNLRO and INVTRRO are used. The same
c   strategy at the velocity field is used, except that the scalar
c   field does not need any correction.
c
c   All variables are located on a staggered grid with the velocities
c   on the faces of the computational cell and all the scalars at the
c   centre. This is important when terms belonging to different equations
c   are avaluated.
c
c   Further details of the scheme can be found in the paper
c   "A finite-difference scheme for three-dimensional incompressible
c    flows in cylindrical coordinates" by R. Verzicco and P. Orlandi
c    J. of Comp. Phys. 1996.
c
c
      subroutine tschem
      use param
      use mpih
      use parallel_readwrite
      use mpi_param, only: kstart,kend
      use exchange
      use local_arrays
      implicit none
      integer :: ns
#ifdef DEBUG
      integer :: kstartp
      real :: cksum2,cksum3,mck2,mck3,cksum1,mck1
      integer :: j,k,i
#endif
      
c
c   TIME INTEGRATION : implicit viscous, 3rd order RK (Adams Bashfort)  
c                                                                       
      do 2000 ns=1,nsst                                                 
        al=alm(ns)
        ga=gam(ns)
        ro=rom(ns)
cm================================       
        
        call hdnl1                    !! NON LINEAR TERMS
#ifdef DEBUG
        mck2=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck2=mck2+dq(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)

        if(myid.eq.0) then
        write(*,*) 'dqcksum= ',cksum2
        write(*,*) 'starting hdnl2'
        endif
#endif
        call hdnl2                 !!  "    "      "
        
#ifdef DEBUG
        mck2=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck2=mck2+dph(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)

        if(myid.eq.0) then
        write(*,*) 'dphcksum= ',cksum2
        write(*,*) 'starting hdnl3'
        endif
#endif
        call hdnl3                          !!  "    "      "
#ifdef DEBUG
        mck2=0.0d0
      if(kstart.eq.1) then
      kstartp=2
      else
      kstartp=kstart
      endif
        do k=kstartp,kend
        do j=1,n2m
        do i=1,n1m
        mck2=mck2+qcap(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'qpapcksum= ',cksum2
        write(*,*) 'starting hdnlro'
        endif
#endif
        call hdnlro                         !!  "    "      "
         
        call invtr1                        !! DQ1HAT=Q1HAT-Q1(N)
        
        call update_lower_ghost(n1,n2,q1)
        
        call update_lower_ghost(n1,n2,dq)
  
#ifdef DEBUG
        mck1=0.0d0
        mck2=0.0d0
        mck3=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck1=mck1+q1(i,j,k)
        mck2=mck2+q2(i,j,k)
        mck3=mck3+q3(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck1,cksum1,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        call MPI_REDUCE(mck3,cksum3,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'q1cksum= ',cksum1
        write(*,*) 'q2cksum= ',cksum2
        write(*,*) 'q3cksum= ',cksum3
        write(*,*) 'starting invtr2'
        endif
#endif
        call invtr2                     !! DQ2HAT=Q2HAT-Q2(N)

#ifdef DEBUG
        mck2=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck2 = mck2+q2(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'q2cksum= ',cksum2
        write(*,*) 'starting invtr3'
        endif
#endif
        call invtr3     !! DQ3HAT=Q3HAT-Q3(N)

        call update_upper_ghost(n1,n2,q3)
        
#ifdef DEBUG
        mck3=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck3 = mck3+q3(i,j,k)
        enddo
        enddo
        enddo
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
        call MPI_REDUCE(mck3,cksum3,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'q3cksum= ',cksum3
        write(*,*) 'starting divg'
        endif
#endif
        call divg !here only q3 ghost(up) cell are needed
        
#ifdef DEBUG
        mck2=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck2=mck2+dph(i,j,k)
        enddo
        enddo
        enddo
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'dphcksum= ',cksum2
        write(*,*) 'starting phcalcTP'
        endif
#endif
        call phcalcTP
        
#ifdef DEBUG
        mck2=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck2=mck2+dph(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'dphcksum= ',cksum2
        write(*,*) 'starting updvp'
        endif
#endif

        call update_both_ghosts(n1+1,n2,dph)
        
        call updvp                 !! SOLENOIDAL VEL FIELD
        
        call update_both_ghosts(n1,n2,q1)
        call update_both_ghosts(n1,n2,q2)
        call update_both_ghosts(n1,n2,q3)
        
#ifdef DEBUG
        mck1=0.0d0
        mck2=0.0d0
        mck3=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck1=mck1+q1(i,j,k)
        mck2=mck2+q2(i,j,k)
        mck3=mck3+q3(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck1,cksum1,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        call MPI_REDUCE(mck3,cksum3,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'q1cksum= ',cksum1
        write(*,*) 'q2cksum= ',cksum2
        write(*,*) 'q3cksum= ',cksum3
        write(*,*) 'starting invtrro'
        endif
#endif

#ifdef DEBUG
        mck2=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck2=mck2+dens(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'denscksum= ',cksum2
        write(*,*) 'starting prcalc'
        endif
#endif

        call invtrro                              !! DENSITY  ==>>> 
        
        call update_both_ghosts(n1,n2,dens)
        
#ifdef DEBUG
        mck2=0.0d0
        do k=kstart,kend
        do j=1,n2m
        do i=1,n1m
        mck2=mck2+dens(i,j,k)
        enddo
        enddo
        enddo
        call MPI_REDUCE(mck2,cksum2,1,MDP,MPI_SUM,0,
     &      MPI_COMM_WORLD,ierr)
        if(myid.eq.0) then
        write(*,*) 'denscksum= ',cksum2
        write(*,*) 'starting prcalc'
        endif
#endif
        call prcalc                         !! PRESSURE FIELD

        call update_lower_ghost(n1,n2,pr)
        
 2000 continue                                                          
cm================================       
        if(myid .eq. master) then
cm================================
        write(6,*) ' ---------------------------------------- '
        write(6,*) ' T = ',time,' NTIME = ',ntime,' DT = ',dt
cm================================       
        endif
cm================================
      return                                                            
      end                                                               
c
