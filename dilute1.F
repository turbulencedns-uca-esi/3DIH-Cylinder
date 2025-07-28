      program inimov3D
      use hdf5

      IMPLICIT none

      include "mpif.h"
      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: file_grid
      integer(HID_T) :: dset_id
      integer(HID_T) :: dset_grid
      integer(HID_T) :: dspace_id
      integer(HID_T) :: dspace_grid

      integer(HSIZE_T) :: ndims_grid(1)
!EP   Can be made generic by getting sizes from h5 file
      integer, parameter :: n1 = 1537
      integer, parameter :: n2 = 513
      integer, parameter :: n3 = 2048

      real :: tm(1:n1),rm(1:n2),zm(1:n3)

      character*70 namfile
      integer :: i,j,k

      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HSIZE_T) :: dims(3)

      integer(HID_T) :: plist_id
      integer :: n1d,n2d,n3d
      integer(HSIZE_T), dimension(3) :: data_count  
      integer(HSSIZE_T), dimension(3) :: data_offset 

      integer :: ndims

      integer(HSIZE_T) :: dims_grid(1)
      real, allocatable :: tmd(:),rmd(:),zmd(:)

      integer, parameter :: factor = 8

!RO   Sort out MPI definitions

      call h5open_f(hdf_error)
      
      ndims_grid(1) = 1

      namfile='./cordin_info.h5'

      call h5fopen_f(namfile, H5F_ACC_RDONLY_F, file_id, hdf_error) 
 
      call h5dopen_f(file_id, 'tm', dset_id, hdf_error) 
      
      call h5dread_f(dset_id,H5T_NATIVE_DOUBLE,tm(1:n1),ndims_grid
     & ,hdf_error)
 
      call h5dclose_f(dset_id, hdf_error) 
  
      call h5dopen_f(file_id, 'rm', dset_id, hdf_error) 
 
      call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, 
     &   rm(1:n2), ndims_grid, hdf_error) 
 
      call h5dclose_f(dset_id, hdf_error) 
 
      call h5dopen_f(file_id, 'zm', dset_id, hdf_error) 
 
      call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, 
     &   zm(1:n3), ndims_grid, hdf_error) 
 
      call h5dclose_f(dset_id, hdf_error) 
  
      call h5fclose_f(file_id, hdf_error)

      n1d = floor(real(n1/factor));
      n2d = floor(real(n2/factor));
      n3d = floor(real(n3/factor));

      allocate(tmd(1:n1d))
      allocate(rmd(1:n2d))
      allocate(zmd(1:n3d))
!RO   Write the grid information normally
      do k=1,n3d
      do j=1,n2d
      do i=1,n1d
      tmd(i) = tm(i*factor)
      enddo
      rmd(j) = rm(j*factor)
      enddo
      zmd(k) = zm(k*factor)
      enddo

      namfile='./cordin_info1.h5'

      call h5fcreate_f(namfile,H5F_ACC_TRUNC_F,file_grid,hdf_error)

      dims_grid(1)=n1d
      call h5screate_simple_f(1, dims_grid, dspace_grid, hdf_error)
      call h5dcreate_f(file_grid, 'tm', H5T_NATIVE_DOUBLE,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_DOUBLE, tmd(1:n1d),
     &        dims_grid, hdf_error)


      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)

      dims_grid(1)=n2d
      call h5screate_simple_f(1, dims_grid, dspace_grid, hdf_error)

      call h5dcreate_f(file_grid, 'rm', H5T_NATIVE_DOUBLE,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_DOUBLE, rmd(1:n2d),
     &       dims_grid,hdf_error)

      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)

      dims_grid(1)=n3d
      call h5screate_simple_f(1, dims_grid, dspace_grid, hdf_error)
      call h5dcreate_f(file_grid, 'zm', H5T_NATIVE_DOUBLE,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_DOUBLE, zmd(1:n3d),
     &        dims_grid, hdf_error)


      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)

      call h5fclose_f(file_grid, hdf_error)

      end
