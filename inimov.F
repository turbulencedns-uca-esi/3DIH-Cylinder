      subroutine inimov
#ifdef MOVIE
      use mpih
      use param
      use hdf5

      IMPLICIT none

      integer hdf_error,i,j,k

      integer(HID_T) :: file_grid
      integer(HID_T) :: dset_grid
      integer(HID_T) :: dspace_grid

      integer(HSIZE_T) :: dims_grid(1)
      real, allocatable :: tmd(:),rmd(:),zmd(:)

      character*70 namfile
      real :: tm(1:n1m)
      integer :: i,n1d,n2d,n3d


      if (myid.eq.0) then

      n1d = floor(real(n1/factor));
      n2d = floor(real(n2/factor));
      n3d = floor(real(n3/factor));

      allocate(tmd(1:n1d))
      allocate(rmd(1:n2d))
      allocate(zmd(1:n3d))

      do i=1,n1m
      tm(i) = 2*pi*i/n1m
      enddo

      do k=1,n3d
      do j=1,n2d
      do i=1,n1d
      tmd(i) = tm(i*factor)
      enddo
      rmd(j) = rm(j*factor)
      enddo
      zmd(k) = zm(k*factor)
      enddo

      namfile='./cordin_info.h5'

!RO   Write the grid information normally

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
      endif

#endif
      return
      end


