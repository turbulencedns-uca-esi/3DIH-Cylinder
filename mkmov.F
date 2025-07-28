      subroutine mkmov
#ifdef MOVIE
      use local_arrays, only: dens
      use mpi_param
      use mpih
      use hdf5
      use param

      IMPLICIT none

      integer hdf_error

      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace
      integer(HID_T) :: file_densv

      integer(HID_T) :: dset_densv
      character*70 :: filnam1,filnamxdm

      integer :: n1s,n2s,n3s,n1d,n2d,n3d

      integer :: i,j,k

      real,allocatable :: dest(:,:,:)

      integer(HSIZE_T) :: dims(3)

      integer(HID_T) :: file_plist,slab_plist
      integer(HSIZE_T), dimension(3) :: data_count  
      integer(HSSIZE_T), dimension(3) :: data_offset 

      integer :: kstartdil,kenddil,itime
      integer,allocatable :: countkdil(:)
      character*5 ipfi
      real :: tprfi

      integer :: ndims = 3,COMM,INFO

      n1d = floor(real(n1/factor));
      n2d = floor(real(n2/factor));
      n3d = floor(real(n3/factor));
      
      allocate(countkdil(0:numtasks-1))
      allocate(dest(1:n1d,1:n2d,1:n3d))

      call block(n3d,numtasks,myid,kstartdil,kenddil,countkdil)

      deallocate(countkdil)

      do k=kstartdil,kenddil
      do j=1,n2d
      do i=1,n1d
      dest(i,j,k) = dens(i*factor,j*factor,k*factor)
      enddo
      enddo
      enddo

      tprfi = 1/tframe
      itime=nint(time*tprfi)
      write(ipfi,82)itime
   82 format(i5.5)

      filnam1='movie/frame'//ipfi//'.h5'
      filnamxdm = './movie/frame'//ipfi//'.xmf' 

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

      dims(1)=n1d
      dims(2)=n2d
      dims(3)=n3d

      data_count(1) = n1d
      data_count(2) = n2d
      data_count(3) = kenddil-kstartdil+1

      data_offset(1) = 0
      data_offset(2) = 0
      data_offset(3) = kstartdil-1 


!RO   Set up MPI file properties

      call h5pcreate_f(H5P_FILE_ACCESS_F, file_plist, hdf_error)
      call h5pset_fapl_mpio_f(file_plist, comm, info, hdf_error)

      call h5pcreate_f(H5P_DATASET_XFER_F, slab_plist, hdf_error) 
      call h5pset_dxpl_mpio_f(slab_plist, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)

!RO   Create dataspace

      call h5screate_simple_f(ndims, dims, 
     &                        filespace, hdf_error)

!RO   Create dataspace in memory

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

!RO   Open first continua file for dens

      call h5fcreate_f(filnam1, H5F_ACC_TRUNC_F, file_densv, hdf_error,
     &                 access_prp=file_plist)

!RO   Create dataset on file

      call h5dcreate_f(file_densv, 'dens', H5T_NATIVE_DOUBLE,
     &                filespace, dset_densv, hdf_error)

!RO   Set hyperslab

      call h5dget_space_f(dset_densv, slabspace, hdf_error)

      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_densv, H5T_NATIVE_DOUBLE,
     &   dest(1:n1d,1:n2d,kstartdil:kenddil), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

!RO   Close dataset and file for dens

      call h5dclose_f(dset_densv, hdf_error)
      call h5fclose_f(file_densv, hdf_error)

!RO   Close all other stuff

      call h5sclose_f(memspace, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5sclose_f(filespace, hdf_error)
      call h5pclose_f(file_plist, hdf_error)
      call h5pclose_f(slab_plist, hdf_error)

      deallocate(dest)

!EP   Write the xdm

      if (myid.eq.0) then

      open(45,file=filnamxdm,status='unknown')
      rewind(45)
      write(45,'("<?xml version=""1.0"" ?>")')
      write(45,'("<!DOCTYPE Xdmf SYSTEM ""Xdmf.dtd"" []>")')
      write(45,'("<Xdmf Version=""2.0"">")')
      write(45,'("<Domain>")')
      write(45,'("<Grid Name=""RB Cartesian"" GridType=""Uniform"">")')
      write(45,'("<Topology TopologyType=""3DRectMesh"" 
     &NumberOfElements=""",i4," ",i4," ",i4,"""/>")') n3d,n2d,n1d
      write(45,'("<Geometry GeometryType=""VXVYVZ"">")')
      write(45,'("<DataItem Dimensions=""",i4,"""
     & NumberType=""Float"" Precision=""4"" Format=""HDF"">")')n1d
      write(45,'("cordin_info.h5:/tm")')
      write(45,'("</DataItem>")')
      write(45,'("<DataItem Dimensions=""",i4,"""
     & NumberType=""Float"" Precision=""4"" Format=""HDF"">")')n2d
      write(45,'("cordin_info.h5:/rm")')
      write(45,'("</DataItem>")')
      write(45,'("<DataItem Dimensions=""",i4,"""
     & NumberType=""Float"" Precision=""4"" Format=""HDF"">")')n3d
      write(45,'("cordin_info.h5:/zm")')
      write(45,'("</DataItem>")')
      write(45,'("</Geometry>")')
      write(45,'("<Attribute Name=""Temperature""
     & AttributeType=""Scalar"" Center=""Node"">")')
      write(45,'("<DataItem Dimensions=""",i4," ",i4," ",i4,"""
     & NumberType=""Float"" Precision=""4"" Format=""HDF"">")')
     &n3d,n2d,n1d
      write(45,'("frame",i5.5,".h5:/dens")') itime
      write(45,'("</DataItem>")')
      write(45,'("</Attribute>")')
      write(45,'("<Time Value=""",e12.5""" />")') time
      write(45,'("</Grid>")')
      write(45,'("</Domain>")')
      write(45,'("</Xdmf>")')
      close(45)

      endif

#endif
      return                                                          
      end
