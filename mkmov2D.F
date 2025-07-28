c***********************************************************************
      subroutine mkmov2D
#ifdef MOVIE
      use local_arrays, only: dens,q1,q2,q3
      use mpi_param
      use mpih
      use hdf5
      use param

      IMPLICIT NONE

      integer ic,jc,kc

      integer hdf_error
      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HID_T) :: file_derp

      integer(HID_T) :: dset_dens1
      integer(HID_T) :: dset_dens2
      integer(HID_T) :: dset_q11
      integer(HID_T) :: dset_q12
      integer(HID_T) :: dset_q21
      integer(HID_T) :: dset_q22
      integer(HID_T) :: dset_q31
      integer(HID_T) :: dset_q32

      integer(HSIZE_T) :: dims(2)

      integer(HID_T) :: file_plist
      integer(HID_T) :: slab_plist
      integer(HSIZE_T), dimension(2) :: data_count  
      integer(HSSIZE_T), dimension(2) :: data_offset 

      integer :: comm, info

      integer i,j,k
      integer ndims,itime

      real :: tprfi
      character*70 filnam1,filnamxdm
      character*8 ipfi

!RO   Sort out MPI definitions and file names

      tprfi = 1/tframe
      itime=nint(time*tprfi)
      write(ipfi,82)itime
   82 format(i8.8)

      filnam1='movie/frame_'//ipfi//'.h5'

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!RO   Set offsets and element counts

      ndims=2

      dims(1)=n2m
      dims(2)=n3m

      data_count(1) = n2m
      data_count(2) = kend-kstart+1

      data_offset(1) = 0
      data_offset(2) = kstart-1 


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

      call h5fcreate_f(filnam1, H5F_ACC_TRUNC_F, file_derp, hdf_error,
     &                 access_prp=file_plist)

!RO   Create dataset on file

      call h5dcreate_f(file_derp, 'dens_1', H5T_NATIVE_DOUBLE,
     &                filespace, dset_dens1, hdf_error)

      call h5dcreate_f(file_derp, 'dens_2', H5T_NATIVE_DOUBLE,
     &                filespace, dset_dens2, hdf_error)

      call h5dcreate_f(file_derp, 'q1_1', H5T_NATIVE_DOUBLE,
     &                filespace, dset_q11, hdf_error)

      call h5dcreate_f(file_derp, 'q1_2', H5T_NATIVE_DOUBLE,
     &                filespace, dset_q12, hdf_error)

      call h5dcreate_f(file_derp, 'q2_1', H5T_NATIVE_DOUBLE,
     &                filespace, dset_q21, hdf_error)

      call h5dcreate_f(file_derp, 'q2_2', H5T_NATIVE_DOUBLE,
     &                filespace, dset_q22, hdf_error)

      call h5dcreate_f(file_derp, 'q3_1', H5T_NATIVE_DOUBLE,
     &                filespace, dset_q31, hdf_error)

      call h5dcreate_f(file_derp, 'q3_2', H5T_NATIVE_DOUBLE,
     &                filespace, dset_q32, hdf_error)
!RO   Set hyperslab

!EP   DENS
      call h5dget_space_f(dset_dens1, slabspace, hdf_error)

      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_dens1, H5T_NATIVE_DOUBLE,
     &   dens(1,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

      call h5dget_space_f(dset_dens2, slabspace, hdf_error)

      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_dens2, H5T_NATIVE_DOUBLE,
     &   dens(n1m/4,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)


!EP   Q1
      call h5dget_space_f(dset_q11, slabspace, hdf_error)

      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_q11, H5T_NATIVE_DOUBLE,
     &   q1(1,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

      call h5dget_space_f(dset_q12, slabspace, hdf_error)

      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_q12, H5T_NATIVE_DOUBLE,
     &   q1(n1m/4,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

!EP  Q2
      call h5dget_space_f(dset_q21, slabspace, hdf_error)

      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_q21, H5T_NATIVE_DOUBLE,
     &   q2(1,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

      call h5dget_space_f(dset_q22, slabspace, hdf_error)

      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_q22, H5T_NATIVE_DOUBLE,
     &   q2(n1m/4,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

!EP  Q2
      call h5dget_space_f(dset_q31, slabspace, hdf_error)

      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_q31, H5T_NATIVE_DOUBLE,
     &   q3(1,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

      call h5dget_space_f(dset_q32, slabspace, hdf_error)

      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_q32, H5T_NATIVE_DOUBLE,
     &   q3(n1m/4,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)
!RO   Close dataset and file for dens

      call h5dclose_f(dset_dens1, hdf_error)
      call h5dclose_f(dset_dens2, hdf_error)
      call h5dclose_f(dset_q11, hdf_error)
      call h5dclose_f(dset_q12, hdf_error)
      call h5dclose_f(dset_q21, hdf_error)
      call h5dclose_f(dset_q22, hdf_error)
      call h5dclose_f(dset_q31, hdf_error)
      call h5dclose_f(dset_q32, hdf_error)

      call h5fclose_f(file_derp, hdf_error)

!RO   Close all other stuff

      call h5sclose_f(memspace, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5sclose_f(filespace, hdf_error)
      call h5pclose_f(file_plist, hdf_error)
      call h5pclose_f(slab_plist, hdf_error)

#endif
      return                                                          
      end                                                             

