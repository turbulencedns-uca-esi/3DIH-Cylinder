c***********************************************************************
c    
      subroutine stst
#ifdef STATS
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: q1,q2,q3,dens
      use stat_arrays
      use mpih
      real :: my_q2_rms_vol,my_q1_rms_vol,my_q3_rms_vol
      real :: my_q1q2q3_rms_vol,q2_rms_vol,q1_rms_vol
      real :: q3_rms_vol,q1q2q3_rms_vol
      real :: vol, lvol
      integer :: i,j,k


      timeint_cdsp = timeint_cdsp + 1

768   format(6e20.10)

      pi = 2.*asin(1.)

      usn1m = 1.0d0/n1m

      my_q1_rms_vol = 0.0d0
      my_q2_rms_vol = 0.0d0
      my_q3_rms_vol = 0.0d0
      my_q1q2q3_rms_vol = 0.0d0

      do k=kstart,kend
!$OMP  PARALLEL DO
!$OMP$ DEFAULT(SHARED)
!$OMP$ PRIVATE(i,j,lvol)
!$OMP$ SHARED(k)
!$OMP$ REDUCTION(+:my_q1_rms_vol,my_q2_rms_vol)
!$OMP$ REDUCTION(+:my_q3_rms_vol,my_q1q2q3_rms_vol)
         do j=1,n2m
            do i=1,n1m
               q1_me(j,k) = q1_me(j,k) + q1(i,j,k)*usn1m
               q2_me(j,k) = q2_me(j,k) + q2(i,j,k)*usn1m
               q3_me(j,k) = q3_me(j,k) + q3(i,j,k)*usn1m
               dens_me(j,k) = dens_me(j,k) + dens(i,j,k)*usn1m
               q1_rms(j,k) = q1_rms(j,k) + q1(i,j,k)**2*usn1m
               q2_rms(j,k) = q2_rms(j,k) + q2(i,j,k)**2*usn1m
               q3_rms(j,k) = q3_rms(j,k) + q3(i,j,k)**2*usn1m
               dens_rms(j,k) = dens_rms(j,k) + dens(i,j,k)**2*usn1m
               densq3_me(j,k) = densq3_me(j,k) + 
     &                        dens(i,j,k)*q3(i,j,k)*usn1m

               lvol = rm(j)*g2rm(j)*g3rm(k)

               my_q1_rms_vol = my_q1_rms_vol + lvol*q1(i,j,k)**2
               my_q2_rms_vol = my_q2_rms_vol + lvol*q2(i,j,k)**2
               my_q3_rms_vol = my_q3_rms_vol + lvol*q3(i,j,k)**2
               my_q1q2q3_rms_vol = my_q1q2q3_rms_vol + lvol*
     &          (q1(i,j,k)**2+q2(i,j,k)**2+q3(i,j,k)**2)  
            end do
         end do
!$OMP  END PARALLEL DO
      end do

      call MPI_REDUCE(my_q1_rms_vol,q1_rms_vol,1,MDP,MPI_SUM,0,
     & MPI_COMM_WORLD,ierr)
      call MPI_REDUCE(my_q2_rms_vol,q2_rms_vol,1,MDP,MPI_SUM,0,
     & MPI_COMM_WORLD,ierr)
      call MPI_REDUCE(my_q3_rms_vol,q3_rms_vol,1,MDP,MPI_SUM,0,
     & MPI_COMM_WORLD,ierr)
      call MPI_REDUCE(my_q1q2q3_rms_vol,q1q2q3_rms_vol,1,MDP,
     & MPI_SUM,0,MPI_COMM_WORLD,ierr)


      if(myid.eq.0) then
        volt = 1.d0/( pi*r0**2*alx3*dx1*dx2*dx3)
        rradpr=dsqrt(ray/pra)
        q1_rms_vol=dsqrt(q1_rms_vol*volt)*rradpr
        q2_rms_vol=dsqrt(q2_rms_vol*volt)*rradpr
        q3_rms_vol=dsqrt(q3_rms_vol*volt)*rradpr
        q1q2q3_rms_vol=dsqrt(q1q2q3_rms_vol*volt)*rradpr
      
       write(94,768) time,q1_rms_vol,q2_rms_vol,q3_rms_vol,
     & q1q2q3_rms_vol
      endif

#endif
      return  
      end
c    
c***********************************************************************
      subroutine ststwr
#ifdef STATS
      use mpih
      use param
      use mpi_param, only: kstart,kend
      use stat_arrays
      use hdf5

      implicit none

      integer nfield

      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HID_T) :: dset_q1me
      integer(HID_T) :: dset_q2me
      integer(HID_T) :: dset_q3me
      integer(HID_T) :: dset_densme

      integer(HID_T) :: dset_q1rms
      integer(HID_T) :: dset_q2rms
      integer(HID_T) :: dset_q3rms
      integer(HID_T) :: dset_densrms
      integer(HID_T) :: dset_densq3me

      integer(HID_T) :: dset_kindiss
      integer(HID_T) :: dset_thediss

      integer(HSIZE_T) :: dims(2)

      integer(HSIZE_T) :: dims_grid(1)
      integer(HID_T) :: dset_grid
      integer(HID_T) :: dspace_grid

      integer(HID_T) :: plist_id
      integer(HSIZE_T), dimension(2) :: data_count  
      integer(HSSIZE_T), dimension(2) :: data_offset 

      integer :: comm, info
      integer :: ndims,k,j

      real :: tprfi,invtime
      integer :: itime

      character*30 filnam1
      character*30 filnamgrid

      
!RO   Sort out MPI definitions

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!RO   Form the name of the file

      filnam1 = 'stafield_data.h5'

!RO   Set offsets and element counts
   
      ndims = 2

      dims(1)=n2m
      dims(2)=n3m

      call h5screate_simple_f(ndims, dims, 
     &                        filespace, hdf_error)

      data_count(1) = n2m
      data_count(2) = kend-kstart+1

      data_offset(1) = 0
      data_offset(2) = kstart-1

!RO   Open file and create dataspace

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam1, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

!RO   Create the datasets with default properties.

      call h5dcreate_f(file_id, 'Vth_mean', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q1me, hdf_error)

      call h5dcreate_f(file_id, 'Vr_mean', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q2me, hdf_error)

      call h5dcreate_f(file_id, 'Vz_mean', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q3me, hdf_error)

      call h5dcreate_f(file_id, 'dens_mean', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_densme, hdf_error)

      call h5dcreate_f(file_id, 'Vth_rms', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q1rms, hdf_error)

      call h5dcreate_f(file_id, 'Vr_rms', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q2rms, hdf_error)

      call h5dcreate_f(file_id, 'Vz_rms', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q3rms, hdf_error)

      call h5dcreate_f(file_id, 'dens_rms', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_densrms, hdf_error)

      call h5dcreate_f(file_id, 'kindiss_mean', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_kindiss, hdf_error)

      call h5dcreate_f(file_id, 'thediss_mean', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_thediss, hdf_error)

      call h5dcreate_f(file_id, 'densq3_mean', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_densq3me, hdf_error)

      call h5sclose_f(filespace, hdf_error)

!RO   Create dataspace in memory

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 


!RO   Select hyperslab  and then write it

!RO   Q1me


      call h5dget_space_f(dset_q1me, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q1me, H5T_NATIVE_DOUBLE,
     &   q1_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q2me

      call h5dget_space_f(dset_q2me, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q2me, H5T_NATIVE_DOUBLE,
     &   q2_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q3me

      call h5dget_space_f(dset_q3me, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q3me, H5T_NATIVE_DOUBLE,
     &   q3_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   densme

      call h5dget_space_f(dset_densme, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_densme, H5T_NATIVE_DOUBLE,
     &   dens_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q1rms

      call h5dget_space_f(dset_q1rms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q1rms, H5T_NATIVE_DOUBLE,
     &   q1_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q2rms

      call h5dget_space_f(dset_q2rms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q2rms, H5T_NATIVE_DOUBLE,
     &   q2_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q3rms

      call h5dget_space_f(dset_q3rms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q3rms, H5T_NATIVE_DOUBLE,
     &   q3_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   densrms

      call h5dget_space_f(dset_densrms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_densrms, H5T_NATIVE_DOUBLE,
     &   dens_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   kindiss

      call h5dget_space_f(dset_kindiss, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_kindiss, H5T_NATIVE_DOUBLE,
     &   disste(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   thediss

      call h5dget_space_f(dset_thediss, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_thediss, H5T_NATIVE_DOUBLE,
     &   dissth(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   densq3

      call h5dget_space_f(dset_thediss, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_densq3me, H5T_NATIVE_DOUBLE,
     &   densq3_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!RO   Close properties and datasets

      call h5dclose_f(dset_q1me, hdf_error)
      call h5dclose_f(dset_q2me, hdf_error)
      call h5dclose_f(dset_q3me, hdf_error)
      call h5dclose_f(dset_densme, hdf_error)

      call h5dclose_f(dset_q1rms, hdf_error)
      call h5dclose_f(dset_q2rms, hdf_error)
      call h5dclose_f(dset_q3rms, hdf_error)
      call h5dclose_f(dset_densrms, hdf_error)

      call h5dclose_f(dset_kindiss, hdf_error)
      call h5dclose_f(dset_thediss, hdf_error)

      call h5dclose_f(dset_densq3me, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!RO   Write the grid & statistics information
!RO   only if master process

      call MPI_BARRIER(MPI_COMM_WORLD,ierr)

      if (myid.eq.0) then

      ndims=1

      filnamgrid = 'stafield_master.h5'
      call h5fcreate_f(filnamgrid,H5F_ACC_TRUNC_F, file_id, hdf_error)

!RO   Write amount of averages 

      dims_grid(1)=1
      call h5screate_simple_f(ndims, dims_grid, dspace_grid, hdf_error)

      call h5dcreate_f(file_id, 'averaging_time', H5T_NATIVE_INTEGER,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_INTEGER, timeint_cdsp,
     &       dims_grid,hdf_error)

      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)

!RO   Write Reynolds number

      dims_grid(1)=1
      call h5screate_simple_f(ndims, dims_grid, dspace_grid, hdf_error)

      call h5dcreate_f(file_id, 'Ra', H5T_NATIVE_DOUBLE,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_DOUBLE, ray,
     &       dims_grid,hdf_error)

      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)
     &     

!EP   Write Prandtl number

      dims_grid(1)=1
      call h5screate_simple_f(ndims, dims_grid, dspace_grid, hdf_error)

      call h5dcreate_f(file_id, 'Pr', H5T_NATIVE_DOUBLE,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_DOUBLE, pra,
     &       dims_grid,hdf_error)

      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)
     &     

!RO   Write the grid information 

      dims_grid(1)=n2m
      call h5screate_simple_f(ndims, dims_grid, dspace_grid, hdf_error)

      call h5dcreate_f(file_id, 'R_cordin', H5T_NATIVE_DOUBLE,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_DOUBLE, rm(1:n2m),
     &       dims_grid,hdf_error)

      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)

      dims_grid(1)=n3m
      call h5screate_simple_f(ndims, dims_grid, dspace_grid, hdf_error)
      call h5dcreate_f(file_id, 'Z_cordin', H5T_NATIVE_DOUBLE,
     &                dspace_grid, dset_grid, hdf_error)

      call h5dwrite_f(dset_grid, H5T_NATIVE_DOUBLE, zm(1:n3m),
     &        dims_grid, hdf_error)


      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)

!RO   Close file

      call h5fclose_f(file_id, hdf_error)

      endif

#endif
      return  
      end
c 
c***********************************************************************

      subroutine initstst
#ifdef STATS
      use param
      use mpi_param, only: kstart,kend
      use stat_arrays
      use mpih
      use hdf5
      implicit none
      character*32 fname
      integer :: j,k
      real :: dummy

      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: filespace
      integer(HID_T) :: memspace
      integer(HID_T) :: slabspace

      integer(HID_T) :: dset_q1me
      integer(HID_T) :: dset_q2me
      integer(HID_T) :: dset_q3me
      integer(HID_T) :: dset_densme

      integer(HID_T) :: dset_q1rms
      integer(HID_T) :: dset_q2rms
      integer(HID_T) :: dset_q3rms
      integer(HID_T) :: dset_densrms
      integer(HID_T) :: dset_densq3me

      integer(HID_T) :: dset_kindiss
      integer(HID_T) :: dset_thediss

      integer(HSIZE_T) :: dims(2)

      integer(HSIZE_T) :: dims_grid(1)
      integer(HID_T) :: dset_grid
      integer(HID_T) :: dspace_grid

      integer(HID_T) :: plist_id
      integer(HID_T) :: plist_full
      integer(HSIZE_T), dimension(2) :: data_count  
      integer(HSSIZE_T), dimension(2) :: data_offset 

      integer :: comm, info
      integer :: ndims

      real tprfi
      integer itime

      character*30 filnam1
      character*30 filnamgrid

!EP   Read or initialize stat arrays

      if(starea.eq.1) then

!RO   Sort out MPI definitions

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!RO   Form the name of the file

      filnam1 = 'stafield_data.h5'
      filnamgrid = 'stafield_master.h5'

!RO   Set offsets and element counts
   
      ndims = 2

      dims(1)=n2m
      dims(2)=n3m

      data_count(1)=n2m
      data_count(2)=kend-kstart+1

      data_offset(1) = 0
      data_offset(2) = kstart-1
         
!RO   Open file and create dataspace

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_full, hdf_error)
      call h5pset_fapl_mpio_f(plist_full, comm, info, hdf_error)

      call h5fopen_f(filnam1, H5F_ACC_RDONLY_F, file_id, hdf_error,
     &                 access_prp=plist_full)


!RO   Create the datasets with default properties.

      call h5dopen_f(file_id, 'Vth_mean', 
     &                dset_q1me, hdf_error)

      call h5dopen_f(file_id, 'Vr_mean',
     &                dset_q2me, hdf_error)

      call h5dopen_f(file_id, 'Vz_mean', 
     &                dset_q3me, hdf_error)

      call h5dopen_f(file_id, 'dens_mean',
     &                dset_densme, hdf_error)

      call h5dopen_f(file_id, 'Vth_rms',
     &                dset_q1rms, hdf_error)

      call h5dopen_f(file_id, 'Vr_rms',
     &                dset_q2rms, hdf_error)

      call h5dopen_f(file_id, 'Vz_rms',
     &                dset_q3rms, hdf_error)

      call h5dopen_f(file_id, 'dens_rms',
     &                dset_densrms, hdf_error)

      call h5dopen_f(file_id, 'kindiss_mean',
     &                dset_kindiss, hdf_error)

      call h5dopen_f(file_id, 'thediss_mean',
     &                dset_thediss, hdf_error)

      call h5dopen_f(file_id, 'densq3_mean',
     &                dset_densq3me, hdf_error)

!RO   Create dataspace in memory

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

!RO   Select hyperslab  and then read it

!RO   Q1me

      call h5dget_space_f(dset_q1me, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_q1me, H5T_NATIVE_DOUBLE,
     &   q1_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q2me

      call h5dget_space_f(dset_q2me, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_q2me, H5T_NATIVE_DOUBLE,
     &   q2_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q3me

      call h5dget_space_f(dset_q3me, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_q3me, H5T_NATIVE_DOUBLE,
     &   q3_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   densme

      call h5dget_space_f(dset_densme, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_densme, H5T_NATIVE_DOUBLE,
     &   dens_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q1rms

      call h5dget_space_f(dset_q1rms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_q1rms, H5T_NATIVE_DOUBLE,
     &   q1_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q2rms

      call h5dget_space_f(dset_q2rms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_q2rms, H5T_NATIVE_DOUBLE,
     &   q2_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   Q3rms

      call h5dget_space_f(dset_q3rms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_q3rms, H5T_NATIVE_DOUBLE,
     &   q3_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   densrms

      call h5dget_space_f(dset_densrms, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_densrms, H5T_NATIVE_DOUBLE,
     &   dens_rms(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   kindiss

      call h5dget_space_f(dset_kindiss, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_kindiss, H5T_NATIVE_DOUBLE,
     &   disste(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   thediss

      call h5dget_space_f(dset_thediss, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_thediss, H5T_NATIVE_DOUBLE,
     &   dissth(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!EP   densq3me

      call h5dget_space_f(dset_thediss, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_densq3me, H5T_NATIVE_DOUBLE,
     &   densq3_me(1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

!RO   Close properties and datasets and file

      call h5dclose_f(dset_q1me, hdf_error)
      call h5dclose_f(dset_q2me, hdf_error)
      call h5dclose_f(dset_q3me, hdf_error)
      call h5dclose_f(dset_densme, hdf_error)

      call h5dclose_f(dset_q1rms, hdf_error)
      call h5dclose_f(dset_q2rms, hdf_error)
      call h5dclose_f(dset_q3rms, hdf_error)
      call h5dclose_f(dset_densrms, hdf_error)

      call h5dclose_f(dset_kindiss, hdf_error)
      call h5dclose_f(dset_thediss, hdf_error)

      call h5dclose_f(dset_densq3me, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5sclose_f(slabspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)


!RO   Read the grid & statistics information

      ndims=1
      dims_grid(1)=1

      call h5fopen_f(filnamgrid, H5F_ACC_RDONLY_F, file_id, hdf_error,
     &                 access_prp=plist_full)

      call h5screate_simple_f(ndims, dims_grid, dspace_grid, hdf_error)

      call h5dopen_f(file_id, 'averaging_time', dset_grid, hdf_error)

      call h5dread_f(dset_grid, H5T_NATIVE_INTEGER, timeint_cdsp,
     &       dims_grid,hdf_error)

      call h5dclose_f(dset_grid, hdf_error)
      call h5sclose_f(dspace_grid, hdf_error)
     &     

      call h5pclose_f(plist_full, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP starea.eq.0
      else
      
      timeint_cdsp = 0

!EP   Initialize to 0

      do k=kstart,kend
!$OMP  PARALLEL DO
!$OMP$ DEFAULT(SHARED)
!$OMP$ PRIVATE(j)
      do j=1,n2m
       q1_me(j,k)    =0.0d0
       q2_me(j,k)    =0.0d0
       q3_me(j,k)    =0.0d0
       dens_me(j,k)  =0.0d0
       q1_rms(j,k)   =0.0d0
       q2_rms(j,k)   =0.0d0
       q3_rms(j,k)   =0.0d0
       dens_rms(j,k) =0.0d0
       disste(j,k) = 0.0d0
       dissth(j,k) = 0.0d0
       densq3_me(j,k) = 0.0d0
      enddo
!$OMP  END PARALLEL DO 
      enddo

      endif

#endif
      return
      end
