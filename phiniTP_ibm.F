************************************************************************
c  this subroutine perform the calculation of trigz for temperton fft
c
      subroutine fftqua
      use param
cm      pi=2.*asin(1.)
      n1mh=n1m/2+1
      n1mp=n1mh+1
c
c     wave number definition
c
      do 18 i=1,n1mh
        ap(i)=(i-1)*2.d0*pi
   18 continue
      do 19 i=n1mp,n1m
        ap(i)=-(n1m-i+1)*2.d0*pi
   19 continue
c
c   modified wave number
c
      do 28 i=1,n1m
        ak1(i)=2.d0*(1.d0-cos(ap(i)/n1m))*dx1q
   28 continue
c
      return
      end
c=====================================================
      subroutine phiniTP
      use mpih
      use param
      use lapack_blas
      implicit none
      EXTERNAL DGEEV
      EXTERNAL DGESV     
cm--------------------Standard Lapack Variables--------------------
      CHARACTER :: JOBVL, JOBVR
      INTEGER   :: INFO, LWORK
      INTEGER   :: LDA,LDB, LDVL, LDVR, NRHS
      INTEGER   :: LWMAX
      PARAMETER  ( LWMAX = 4*m3 )
cm    PARAMETER  ( LWMAX = m3*m3 )
      PARAMETER  ( LDA = m3, LDVL = 1, LDVR = m3 ,LDB = m3)
cm    PARAMETER  ( LDA = m3, LDVL = m3, LDVR = m3 ,LDB = m3) 
cm    LDVL=m3 if both left and right eigenvetors are computed     
      double precision VL(LDVL,m3), VR(LDVR,m3),WI(m3), WORKE(LWMAX) 
      double precision bmmt(m3, m3 )
      integer   IPIV( m3 )
cm----------------------------------------------------------
cm------------ Extra variables for IBM ESSL V4.4 of LAPACK
      double complex :: We(m3), Ze(m3,m3)
      integer :: IOPT, LDZ, NAUX
      parameter ( IOPT = 1 )
      parameter ( LDZ = m3 )
      parameter (NAUX = 2*m3 )
      double precision :: AUX(NAUX)
      real    :: DUMMY
cm    We is the array of complex eigenvaules and Ze is the matrix consists
cm    of complex eigenvectors of AX=Lambda*X linear system            
cm----------------------------------------------------------      
      integer :: i,j,k,kc,kcp,kcm,mw 
cm      

      do j=1,n3m
        do k=1,n3m
          bmmt(j,k)=0.0d0
          zmm(j,k)=0.0d0
          zmmt(j,k)=0.0d0
          if (j.eq.k) then
            bmmt(j,k)=1.0d0
            zmm(j,k)=1.0d0
            zmmt(j,k)=1.0d0
          end if
        enddo
      enddo 

cm=================call standard version of DGEEV====================
#ifdef LNETLIB
*
*     Query the optimal workspace.
*
      LWORK = -1
      CALL DGEEV('N','V',n3m, bmmt,LDA,WR,WI,VL, LDVL,
     $            VR, LDVR, worke, LWORK, INFO )
      LWORK = MIN( LWMAX, INT( worke( 1 ) ) )
      
      
      if(myid.eq.0) write(6,*)"Hello==========",worke(1)
       
      mw=lwork
      if(mw.gt.(m3*m2)) then
        if(myid .eq. 0) then    
        write(6,*) ' WARNING THE ARRAY W HAS INSUFFICIENT '
        write(6,*) ' DIMENSIONS : mw = ',mw
        stop
        endif
      end if

#endif
cm======================================================================
      call tridiag_matrices

      do kc = 1, n3m
         bmmt(kc,kc) = acphk(kc)
craf         write(6,*) acphk(kc), apphk(kc), amphk(kc)
         kcp = kc+1
         if (kcp.le.n3m) bmmt(kc,kcp) = apphk(kc)
         kcm = kc-1
         if (kcm.ge.1) bmmt(kc,kcm) = amphk(kc) 
      end do

CRAF      CALL PRINT_MATRIX( 'Original A', n3m, n3m, bmmt, LDA )

cm====================call standard DGEEV=======================
#ifdef LNETLIB
*
*     Solve eigenproblem.
*
      CALL DGEEV( 'N', 'V', n3m, bmmt, LDA, WR, WI, VL, LDVL,
     $            VR, LDVR, WORKE, LWORK, INFO )
*
*     Check for convergence.
*
      IF( INFO.GT.0 ) THEN
         if( myid .eq. 0) then 
         WRITE(*,*)'The algorithm failed to compute eigenvalues.'
         endif
         STOP
      END IF
 
cm    save right eigenvectors to zmm      
      zmm(1:n3m,1:n3m) = VR(1:n3m,1:n3m) 

#endif      
c    
c================ Call IBM ESSL version of DGEEV=======================
#ifdef LIBM

      call DGEEV(IOPT,bmmt,LDA,We,Ze,LDZ,DUMMY,n3m, AUX, NAUX)
      
cm    save real part of Ze to zmm      
      do j = 1,n3m
       do i = 1,n3m
cm         zmm(i,j) = VR(i,j)
          zmm(i,j) = real(Ze(i,j))
          !if(myid .eq. 0) write(21,*) zmm(i,j)
       end do
      end do
    
      VR(1:n3m,1:n3m)=zmm(1:n3m,1:n3m)

cm    save real real eigenvalues to WR      
      do i=1,n3m
         WR(i) = real(We(i))
         !if(myid .eq. 0) write(22,*) WR(i)
      enddo

#endif
cm==================================================================
cm    solve ZZ^(-1)=I or AX=B to get inverse of Z

      CALL DGESV( n3m, n3m, vr, LDA, IPIV, zmmt, LDB, INFO )

*     Check for the exact singularity.
*
      IF( INFO.GT.0 ) THEN
        if(myid .eq. 0) then
         WRITE(*,*)'The diagonal element of the triangular factor of A,'
         WRITE(*,*)'U(',INFO,',',INFO,') is zero, so that'
         WRITE(*,*)'A is singular; the solution could not be computed.'
        endif
         STOP
      END IF


      return
      end
c=======================================================================
      subroutine tridiag_matrices
      use param
      implicit none
      integer  :: n1mh
      integer  :: ii,ic,jc,jp,kc,km,kp
      real :: ugmmm,a22icc,a22icp,ac2,a33icc,a33icp
c
      call fftqua
      n1mh=n1m/2+1
c
c   tridiagonal matrix coefficients at each k and i
c   x1 and x3 cartesian coordinates
c
      do jc=1,n2m
        jp=jpv(jc)
        a22icc=rc(jc)*jmc(jc)*dx2q/g2rc(jc)
        a22icp=rc(jp)*jpc(jc)*dx2q/g2rc(jp)
        ac2=-(a22icc+a22icp)
        ugmmm=1.0d0/(rm(jc)*g2rm(jc))
        amphj(jc)=a22icc*ugmmm
        apphj(jc)=a22icp*ugmmm
        acphjj(jc)=-(amphj(jc)+apphj(jc))
      end do
c
      do ic=1,n1mh
        do jc=1,n2m
          acphj(ic,jc)=acphjj(jc)-ak1(ic)/rm(jc)**2*iaxsy
        enddo
      enddo
      do ic=1,n1mh
        ii = ic + n1mh
        do jc=1,n2m
          acphj(ii,jc)=acphj(ic,jc)
        enddo
      enddo
      do kc=1,n3m
        km=kmv(kc)
        kp=kpv(kc)
        a33icc=kmc(kc)*dx3q/g3rc(kc)
        a33icp=kpc(kc)*dx3q/g3rc(kp)
        ugmmm=1.0d0/g3rm(kc)
        amphk(kc)=a33icc*ugmmm
        apphk(kc)=a33icp*ugmmm
        acphk(kc)=-(amphk(kc)+apphk(kc))
      enddo
c
      end subroutine tridiag_matrices
c==================================================
