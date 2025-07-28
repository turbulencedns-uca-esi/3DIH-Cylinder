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
        ak1(i)=2.d0*(1.d0-dcos(ap(i)/n1m))*dx1q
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
      
c*********** Lapack Variables ************     
c      character :: JOBVL, JOBVR
c      integer :: LDA, LDB, LDVL, LDVR
c
c      integer :: INFO, LWORK, LWMAX
c     integer, pointer, dimension(:) :: IPIV
c     real, pointer, dimension(:) ::  WI, WORKE
c      real, pointer, dimension(:,:) :: bmmt,VL, VR
c---------------------------------------------------------
      integer LDB,LDC
      CHARACTER  JOBVL, JOBVR
      INTEGER    LDA, LDVL, LDVR, NRHS
      PARAMETER  ( LDA = m3, LDVL = 1, LDVR = m3 ,LDB = m3)
      PARAMETER  ( LDC = m3)
      INTEGER    LWMAX
      PARAMETER  ( LWMAX = m3*m3 )
cm*     .. Scalars  for tensor product method..
      INTEGER          INFO, LWORK
cm*
cm*     .. Arrays for tensor product method ..
      double precision VL( LDVL, m3 ), VR( LDVR, m3 ),
     $           WI( m3 ), worke(lwmax)

cm     $          zmm( m3, m3 ), zmmt(m3, m3 )
      double precision bmmt( m3, m3 )
      integer   IPIV( m3 )
cm      common /tensor/ VL,VR,WR,WI,WORKE,zmm,zmmt,bmmt
c--------------------------------------------------------
        integer :: i,j,k,kc,kcp,kcm,mw 
        real :: sum
c
c        LDA  = m3
c        LDVL = m3
c        LDVR = m3 
c        LDB  = m3
c        LWMAX = m3*m3
c        allocate( IPIV( 1:m3 ) )
c        allocate( WI(1: m3 ))
!        allocate( WR(1: m3 ))
c        allocate(VL(1: LDVL, 1:m3 ))
c        allocate(VR(1: LDVR,1: m3 ))
c        allocate(bmmt( 1:m3, 1:m3 ))
c*******************************************      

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

*
*     Query the optimal workspace.
*
      LWORK = -1
      CALL DGEEV('N','V',n3m, bmmt,LDA,WR,WI,VL, LDVL,
     $            VR, LDVR, worke, LWORK, INFO )
      mw = MIN( LWMAX, INT( worke( 1 ) ) )
      LWORK = m3*m3
      !write(*,*)"Hello",worke(1)

      if(mw.gt.LWORK) then
        if(myid .eq. 0) then    
        write(6,*) ' WARNING THE ARRAY W HAS INSUFFICIENT '
        write(6,*) ' DIMENSIONS : mw = ',mw
        endif
      end if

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

*
*     Print eigenvalues.
*
craf      CALL PRINT_EIGENVALUES( 'Eigenvalues', n3m, WR, WI )

      do j = 1,n3m
       sum = 0.0d0
       do i = 1,n3m
         zmm(i,j) = VR(i,j)
         sum = sum + vr(i,j)**2
       end do
craf         write(6,*) sum
      end do



      CALL DGESV( n3m, n3m, vr, LDA, IPIV, zmmt, LDB, INFO )

craf      CALL PRINT_MATRIX( 'Original Z', n3m, n3m, zmm, LDA )
craf      CALL PRINT_MATRIX( 'Original Z', n3m, n3m, zmmt, LDA )
*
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

cm
c      deallocate(IPIV)
c      deallocate(WI)
c      deallocate(WORKE)
c      deallocate(VL)
c      deallocate(VR)
      
c      deallocate(bmmt)     
cm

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
