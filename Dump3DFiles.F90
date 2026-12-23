!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: Dump3DFiles.F90                                !
!    CONTAINS: subroutines InitDump3D, Dump3DFiles        !
!                                                         !
!    PURPOSE: Write the 3D temperature field every tframe !
!     (movie = 1), keeping one point every movie_skip in  !
!     each direction, with an XDMF file to open it in     !
!     ParaView or VisIt                                   !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     Write the coordinates of the points kept, movie/cordin_info.h5

      subroutine InitDump3D
      use mpih
      use param
      implicit none
      integer :: n1d,n2d,n3d
      character(len=20), parameter :: fnam='movie/cordin_info.h5'

      if(myid.ne.0) return
      n1d=nth/factor
      n2d=nr/factor
      n3d=nz/factor
      call HdfCreateFile(fnam)
      call HdfWriteReal1D(fnam,'tm',n1d,0,thetam(factor:n1d*factor:factor))
      call HdfWriteReal1D(fnam,'rm',n2d,0,rm(factor:n2d*factor:factor))
      call HdfWriteReal1D(fnam,'zm',n3d,0,zm(factor:n3d*factor:factor))

      return
      end subroutine InitDump3D

!==============================================================================

      subroutine Dump3DFiles
      use local_arrays, only: temp
      use mpi_param, only: kstart,kend
      use mpih
      use param
      implicit none
      integer :: n1d,n2d,n3d,k1,k2,nk,u
      character(len=8) :: ipfi

      n1d=nth/factor
      n2d=nr/factor
      n3d=nz/factor
!     this process has the planes k1*factor ... k2*factor (maybe none)
      k1=(kstart+factor-1)/factor
      k2=kend/factor
      nk=max(k2-k1+1,0)

      write(ipfi,'(i8.8)') nint(time/tframe)
      call HdfSlab(.true.,.true.,'movie/frame'//ipfi//'.h5','dens',3, &
        (/n1d,n2d,n3d/),(/n1d,n2d,nk/),(/0,0,min(k1-1,n3d)/), &
        n1d*n2d*nk,temp(factor:n1d*factor:factor, &
        factor:n2d*factor:factor,k1*factor:k2*factor:factor))

      if(myid.ne.0) return
      open(newunit=u,file='movie/frame'//ipfi//'.xmf',status='unknown')
      write(u,'(a)') '<?xml version="1.0" ?>'
      write(u,'(a)') '<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd" []>'
      write(u,'(a)') '<Xdmf Version="2.0">'
      write(u,'(a)') '<Domain>'
      write(u,'(a)') '<Grid Name="theta-r-z" GridType="Uniform">'
      write(u,'(a,3(1x,i0),a)') '<Topology TopologyType="3DRectMesh"'// &
        ' NumberOfElements="',n3d,n2d,n1d,'"/>'
      write(u,'(a)') '<Geometry GeometryType="VXVYVZ">'
      call Item((/n1d/),'cordin_info.h5:/tm')
      call Item((/n2d/),'cordin_info.h5:/rm')
      call Item((/n3d/),'cordin_info.h5:/zm')
      write(u,'(a)') '</Geometry>'
      write(u,'(a)') '<Attribute Name="Temperature"'// &
        ' AttributeType="Scalar" Center="Node">'
      call Item((/n3d,n2d,n1d/),'frame'//ipfi//'.h5:/dens')
      write(u,'(a)') '</Attribute>'
      write(u,'(a,es13.5,a)') '<Time Value="',time,'" />'
      write(u,'(a)') '</Grid>'
      write(u,'(a)') '</Domain>'
      write(u,'(a)') '</Xdmf>'
      close(u)

      return

      contains

      subroutine Item(dims,where)
      integer, intent(in) :: dims(:)
      character(*), intent(in) :: where
      write(u,'(a,3(1x,i0))',advance='no') '<DataItem Dimensions="',dims
      write(u,'(a)') '" NumberType="Float" Precision="8" Format="HDF">'
      write(u,'(a)') where
      write(u,'(a)') '</DataItem>'
      end subroutine Item

      end subroutine Dump3DFiles
