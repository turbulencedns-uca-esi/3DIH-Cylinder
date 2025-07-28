c===========================================================
c Declaration of global variables
c***********************************************************      
      module param
        implicit none
        integer :: m1,m2,m3
        integer :: m1m,m2m,m3m
        integer :: m1mh
c       Grid size        
        parameter (m1=65,m2=65,m3=65)
        parameter (m1m=m1-1,m2m=m2-1,m3m=m3-1)
        parameter (m1mh=m1m/2+1)
c==========================================================			
c       read from input file bou.in
c==========================================================
        integer   :: n1, n2, n3
        integer   :: n1p, n2p, n3p
        integer   :: nsst, nwrit, nread, ntst, ireset
        real      :: tprint,tpin,tmax
        real      :: alx3,str3,str
        integer   :: istr,istr3
        real      :: rext
        real      :: ray,ri,usros,usek,pra,dt,resid,cflmax
        integer   :: inslws,inslwn,inslwr,ifugo,icorio,ibuo,isca
        real      :: epsil,rper
        integer   :: lamb, nsect
        integer   :: starea
        real      :: tsta,tframe
        real      :: dtmax,cfllim 
        integer   :: idtv,factor
        integer   :: nson
c=================================================
c       end of input file
c=================================================
        real      :: time
c******* Grid parameters**************************
        real :: dx1,dx2,dx3
        real :: dx1q,dx2q,dx3q
c        
        real, dimension(1:m1) :: thetac,thetam
        real, dimension(1:m2) :: rc,rm,g2rc,g2rm
        real, dimension(1:m3) :: zz,zm,g3rc,g3rm
c====================================================
c******* QUANTITIES FOR DERIVATIVES******************
        real, dimension(1:m2) :: udx2rm,udx1vis1,udx2c
        real, dimension(1:m2) :: udx1vis2,usrm,usrc
        real, dimension(1:m2) :: udx1qc,udx1qm,udx2m
        real, dimension(1:m2) :: rmsg2rm,usg2rc
        real, dimension(1:m3) :: udx3c,udx3m
c==========================================================
c******* Grid indices**************************************
        integer, dimension(1:m1) :: imv,ipv,isym
        integer, dimension(1:m2) :: jmv,jmc,jpv,jpc,jup,jum
        integer, dimension(1:m3) :: kmc,kpc,kmv,kpv,kup,kum
c===========================================================
c******* Metric coefficients *******************************
        real, dimension(1:m2) :: ap1j,ac1j,am1j
        real, dimension(1:m2) :: ap2j,ac2j,am2j
        real, dimension(1:m2) :: ap2je,ac2je,am2je
        real, dimension(1:m2) :: ap3j,ac3j,am3j
        real, dimension(1:m2) :: apscj,acscj,amscj

        real, dimension(1:m3) :: ap3ck,ac3ck,am3ck
        real, dimension(1:m3) :: ap3sk,ac3sk,am3sk
        real, dimension(1:m3) :: ap3ssk,ac3ssk,am3ssk   
c============================================================
c******* Variables for FFTW and Poisson solver****************
c        real w(m2*m3) ! This is for fishpack
        real, dimension(13) :: ifx1
        real, dimension(3*m1/2+1) :: trigx1
        real, dimension(1:m1) :: ak1,ap
        real, dimension(1:m1+1,1:m2) :: acphj
        real, dimension(1:m2) :: amphj,apphj,acphjj
        real, dimension(1:m3) :: amphk,acphk,apphk

        integer, dimension(m1+1) :: imhv
        real     xr(m1m)
        complex  xa(m1mh)
        integer*8 fwd_plan, bck_plan
        
c       trigx1(3*m1/2+1) ak1(m1),ap(m1)
c       real  amphj(m2),acphj(m1+1,m2),apphj(m2),acphjj(m2)
c       real  amphk(m3),acphk(m3),apphk(m3)
c===========================================================
c******* Other variables ***********************************
        integer :: n1m, n2m, n3m
        integer  :: iaxsy
        real :: rint, r0
        real :: ren, pec
        real :: pi
        real :: al,ga,ro
        real :: beta
        real :: qqmax,qqtot
        real :: re
        real :: anusslow,anussupp
        real :: denmax,denmin,densm
        integer :: ntime
        integer, parameter:: ndv=3
        real, dimension(1:ndv) :: vmax
        real, dimension(1:3) :: gam,rom,alm
        real, dimension(1:m1,1:m2) :: denbs,denbn
              
      end module param
      
c************* End of param module******************************
c===============================================================
c******* 3D arrays, dynamically allocated by each process*******
      module local_arrays
        implicit none
        real, allocatable, dimension(:,:,:) :: q1,q2,q3
        real, allocatable, dimension(:,:,:) :: pr,dens,hro,rhs
        real, allocatable, dimension(:,:,:) :: ru1,ru2,ru3,ruro
        real, allocatable, dimension(:,:,:) :: dq,qcap
        real, allocatable, dimension(:,:,:) :: dph
      end module local_arrays
c===============================================
      module tridiag
      implicit none
        
        interface 
        
        subroutine ntrvb_line(am,ac,ap,f,nn,n)
          implicit none
          integer :: nn,n
          real, dimension(nn) :: am, ac, ap, f
        end subroutine ntrvb_line

        subroutine tripvmy_line(ami,aci,api,rrr,n1i,n1f,m1)
          implicit none
          integer :: n1i,n1f,m1
          real, pointer, dimension(:,:) :: ami,aci,api,rrr
        end subroutine tripvmy_line
       
        end interface
      end module tridiag
c====================================================
      module lapack_blas
        use param, only: m3
        implicit none
        double precision, dimension(m3) :: wr
        double precision, dimension(m3,m3) :: zmm,zmmt
 
      end module lapack_blas
c=====================================================       
      module mpih
        implicit none
        include 'mpif.h'
        integer :: myid, numtasks, ierr
        integer, parameter :: master=0
        !integer :: MINT = MPI_INTEGER
        integer :: MDP = MPI_DOUBLE_PRECISION
        integer :: STATUS(MPI_STATUS_SIZE,4)
        integer :: req(1:4)
        integer(kind=MPI_OFFSET_KIND) :: disp, offset
      end module mpih
      
      module mpi_param
        implicit none
        integer :: istart,iend,jstart,jend, kstart,kend
        integer :: di,dj,dk,mydata
        integer, allocatable, dimension(:) :: offseti,offsetj,offsetk
        integer, allocatable, dimension(:) :: counti,countj,countk
        integer, allocatable, dimension(:) :: countf
        integer(8), allocatable, dimension(:) :: offsetf 
      end module mpi_param

      module stat_arrays
      use param
       implicit none
#ifdef STATS
       real, dimension(1:m2,1:m3) :: q1_me,q2_me,q3_me,dens_me,densq3_me
       real, dimension(1:m2,1:m3) :: q1_rms,q2_rms,q3_rms,dens_rms
       real, dimension(1:m2m,1:m3m) :: disste,dissth
       integer :: timeint_cdsp
#endif
       real, dimension(1:m2m) :: g2rm_t,g2rm_t2
       real, dimension(1:m3m) :: g3rm_t,g3rm_t2
       real, dimension(1:m2m,1:m3m) :: dissteinst
      end module stat_arrays
      
#ifdef STATS2
      module stat2_param
        implicit none
        integer :: idprobe1,idprobe2
        integer :: idslab1,idslab2,idslab3,idslab4,idslab5
        integer :: jprobe1,jprobe2,jprobe3
        integer :: kprobe1,kprobe2,kslab1,kslab2,kslab3,kslab4,kslab5
        real    :: probez1,probez2,prober1,prober2,prober3,slabdumpz
      end module stat2_param
#endif
      
c=============================================      
      module exchange
      implicit none
      
        interface 
        
          subroutine update_both_ghosts(n1,n2,q1)
          implicit none
          real, allocatable, dimension(:,:,:) :: q1
          integer :: n1,n2
          end subroutine update_both_ghosts
        
          subroutine update_lower_ghost(n1,n2,q1)
          implicit none
          real, allocatable, dimension(:,:,:) :: q1
          integer :: n1,n2
          end subroutine update_lower_ghost
          
          subroutine update_upper_ghost(n1,n2,q1)
          implicit none
          real, allocatable, dimension(:,:,:) :: q1
          integer :: n1,n2
          end subroutine update_upper_ghost
          
        end interface 
      
      end module exchange
c===================================================      
      module parallel_readwrite
      implicit none 
      
      interface
      
        subroutine test_write(n1,n2, k1,k2, aa ,filename)
          implicit none
          real, allocatable, dimension(:,:,:) :: aa
          character(72) :: filename
          integer :: n1,n2,k1,k2
      
        end subroutine test_write
        
        subroutine test_writem(n1,n2, k1,k2, aa,bb,cc ,filename)
          implicit none
          real, allocatable, dimension(:,:,:) :: aa,bb,cc
          character(72) :: filename
          integer :: n1,n2,k1,k2
      
        end subroutine test_writem
        
      end interface
      
      end module parallel_readwrite

 
c==================================   
      module matrix_transpose
      implicit none
        
        interface 
        
          subroutine PackZ_UnpackPhi(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real, allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackZ_UnpackPhi
        
          subroutine PackPhi_UnpackZ(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real, allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackPhi_UnpackZ
          
          subroutine PackZ_UnpackR(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real, allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackZ_UnpackR
          
          
          subroutine PackR_UnpackZ(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real, allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackR_UnpackZ
        
        end interface 
        
      end module matrix_transpose
 
      
c===============================================

