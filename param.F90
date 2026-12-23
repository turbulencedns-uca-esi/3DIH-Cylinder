!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: param.F90                                      !
!    CONTAINS: modules param, local_arrays, lapack_blas,  !
!     mpih, mpi_param, stat_arrays, stat2_param,          !
!     exchange, matrix_transpose                          !
!                                                         !
!    PURPOSE: Global variables, and interfaces of the     !
!     ghost exchange and the transposes. Array sizes      !
!     follow the grid size in the input file (see         !
!     InitArrays.F90)                                     !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!  Naming: direction 1 is azimuthal (theta), 2 radial (r), 3 axial (z).
!           nth, nr, nz    number of cells
!           n1,  n2, n3    number of grid points, one more than the cells
!           ..c / ..m      quantity at a cell face / cell centre
!
!==============================================================================
      module param
        implicit none
!
!       grid size (nth, nr and nz are read from the input file)
!
        integer :: nth,nr,nz
        integer :: n1,n2,n3
        integer :: n1mh
!
!       input parameters (see ReadInputFile.F90)
!
        integer :: nsst,nread,ntst,ireset
        real(8) :: tpin,tmax,walltimemax
        real(8) :: alx3,str3,str,rext
        integer :: istr,istr3
        real(8) :: ray,pra,usek,usros,dt,resid,cflmax
        integer :: inslws,inslwn,inslwr,ibuo
        integer :: starea
        real(8) :: tsta,tframe
        real(8) :: dtmax,cfllim
        integer :: idtv,factor
!       which output is produced (1 = yes)
        integer :: iostats,iodiss,ioslices,iomovie,iodebug
!
!       time and time stepping
!
        real(8) :: time
        integer :: ntime
        real(8) :: al,ga,ro,beta
        real(8), dimension(1:3) :: gam,rom,alm
!
!       grid: inverse computational spacings (and their squares),
!       coordinates and metric factors
!
        real(8) :: dx1,dx2,dx3
        real(8) :: dx1q,dx2q,dx3q
        real(8) :: r0
        real(8), allocatable, dimension(:) :: thetac,thetam
        real(8), allocatable, dimension(:) :: rc,rm,g2rc,g2rm
        real(8), allocatable, dimension(:) :: zz,zm,g3rc,g3rm
!
!       combinations used in the derivatives
!
        real(8), allocatable, dimension(:) :: udx2rm,udx1vis1,udx2c
        real(8), allocatable, dimension(:) :: udx1vis2,usrm,usrc
        real(8), allocatable, dimension(:) :: udx1qc,udx1qm,udx2m
        real(8), allocatable, dimension(:) :: rmsg2rm
        real(8), allocatable, dimension(:) :: udx3c,udx3m
!
!       neighbour indices; isym is the cell across the axis
!
        integer, allocatable, dimension(:) :: imv,ipv,isym
        integer, allocatable, dimension(:) :: jmv,jmc,jpv,jpc
        integer, allocatable, dimension(:) :: kmc,kpc,kmv,kpv
!
!       coefficients of the second derivatives (set in SetDerivCoefs, CreateGrid.F90):
!       ap (next point), ac (centre), am (previous point)
!
        real(8), allocatable, dimension(:) :: ap1j,ac1j,am1j
        real(8), allocatable, dimension(:) :: ap2j,ac2j,am2j
        real(8), allocatable, dimension(:) :: ap2je,ac2je,am2je
        real(8), allocatable, dimension(:) :: ap3j,ac3j,am3j
        real(8), allocatable, dimension(:) :: apscj,acscj,amscj
        real(8), allocatable, dimension(:) :: ap3ck,ac3ck,am3ck
        real(8), allocatable, dimension(:) :: ap3sk,ac3sk,am3sk
        real(8), allocatable, dimension(:) :: ap3ssk,ac3ssk,am3ssk
!
!       Poisson solver: modified wave numbers, coefficients, FFTW
!
        real(8), allocatable, dimension(:) :: ak1
        real(8), allocatable, dimension(:,:) :: acphj
        real(8), allocatable, dimension(:) :: amphj,apphj,acphjj
        real(8), allocatable, dimension(:) :: amphk,acphk,apphk
        real(8), allocatable, dimension(:) :: xr
        complex(8), allocatable, dimension(:) :: xa
        integer(8) :: fwd_plan,bck_plan
!
!       other variables
!
        real(8) :: ren,pec,pi
        real(8) :: qqmax
        real(8) :: denmax,denmin,densm
        integer, parameter:: ndv=3
        real(8), dimension(1:ndv) :: vmax
!       wall temperatures: denbs lower wall, denbn upper wall
        real(8), allocatable, dimension(:,:) :: denbs,denbn

      end module param
!==============================================================================
!     3D arrays, one slab of k planes per process
!==============================================================================
      module local_arrays
        implicit none
        real(8), allocatable, dimension(:,:,:) :: qt,qr,qz
        real(8), allocatable, dimension(:,:,:) :: pr,temp,hro,rhs
        real(8), allocatable, dimension(:,:,:) :: ru1,ru2,ru3,ruro
        real(8), allocatable, dimension(:,:,:) :: dq,qcap
        real(8), allocatable, dimension(:,:,:) :: dph
      end module local_arrays
!==============================================================================
!     eigenvalues and eigenvectors (and inverse) of the axial operator
!==============================================================================
      module lapack_blas
        implicit none
        real(8), allocatable, dimension(:) :: wr
        real(8), allocatable, dimension(:,:) :: zmm,zmmt
      end module lapack_blas
!==============================================================================
!     MPI and the slab decomposition
!==============================================================================
      module mpih
        implicit none
        include 'mpif.h'
        integer :: myid, numtasks, ierr
        integer, parameter :: master=0
        integer :: MDP = MPI_DOUBLE_PRECISION
        integer :: STATUS(MPI_STATUS_SIZE,4)
        integer :: req(1:4)
      end module mpih

      module mpi_param
        implicit none
        integer :: istart,iend,jstart,jend, kstart,kend
        integer :: di,dj,dk
        integer, allocatable, dimension(:) :: offseti,offsetj,offsetk
        integer, allocatable, dimension(:) :: counti,countj,countk
      end module mpi_param
!==============================================================================
!     theta-averaged statistics, accumulated in time (StatRoutines.F90, CalcDissipationNu.F90)
!==============================================================================
      module stat_arrays
        implicit none
        real(8), allocatable, dimension(:,:) :: q1_me,q2_me,q3_me
        real(8), allocatable, dimension(:,:) :: dens_me,densq3_me
        real(8), allocatable, dimension(:,:) :: q1_rms,q2_rms,q3_rms
        real(8), allocatable, dimension(:,:) :: dens_rms
        real(8), allocatable, dimension(:,:) :: disste,dissth
        integer :: timeint_cdsp
      end module stat_arrays
!==============================================================================
!     location of the probes and slices (SlabDump.F90)
!==============================================================================
      module stat2_param
        implicit none
        integer :: idprobe1,idprobe2
        integer :: idslab1,idslab2,idslab3,idslab4,idslab5
        integer :: jprobe1,jprobe2,jprobe3
        integer :: kprobe1,kprobe2,kslab1,kslab2,kslab3,kslab4,kslab5
        real(8) :: probez1,probez2,prober1,prober2,prober3,slabdumpz
      end module stat2_param
!==============================================================================
!     interfaces of the ghost-plane updates (mpi_routines.F90)
!==============================================================================
      module exchange
      implicit none

        interface

          subroutine update_both_ghosts(n1,n2,q)
          implicit none
          real(8), allocatable, dimension(:,:,:) :: q
          integer :: n1,n2
          end subroutine update_both_ghosts

          subroutine update_lower_ghost(n1,n2,q)
          implicit none
          real(8), allocatable, dimension(:,:,:) :: q
          integer :: n1,n2
          end subroutine update_lower_ghost

          subroutine update_upper_ghost(n1,n2,q)
          implicit none
          real(8), allocatable, dimension(:,:,:) :: q
          integer :: n1,n2
          end subroutine update_upper_ghost

        end interface

      end module exchange
!==============================================================================
!     interfaces of the transposes (matrix_transpose.F90)
!==============================================================================
      module matrix_transpose
      implicit none

        interface

          subroutine PackZ_UnpackPhi(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real(8), allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackZ_UnpackPhi

          subroutine PackPhi_UnpackZ(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real(8), allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackPhi_UnpackZ

          subroutine PackZ_UnpackR(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real(8), allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackZ_UnpackR

          subroutine PackR_UnpackZ(n1,n2,n3,aa,bb)
          implicit none
          integer :: n1,n2,n3
          real(8), allocatable, dimension(:,:,:):: aa,bb
          end subroutine PackR_UnpackZ

        end interface

      end module matrix_transpose
