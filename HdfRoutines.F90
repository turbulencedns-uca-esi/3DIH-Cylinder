!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: HdfRoutines.F90                                !
!    CONTAINS: subroutines HdfStart, HdfClose, HdfSlab,   !
!     HdfCreateFile, HdfWriteReal1D, HdfWriteScalar,      !
!     HdfWriteInt, HdfReadInt                             !
!                                                         !
!    PURPOSE: HDF5 input and output. HdfSlab reads or     !
!     writes one dataset in parallel; the other data      !
!     routines are serial                                 !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine HdfStart
      use hdf5
      implicit none
      integer :: hdf_error
      call h5open_f(hdf_error)
      end subroutine HdfStart

      subroutine HdfClose
      use hdf5
      implicit none
      integer :: hdf_error
      call h5close_f(hdf_error)
      end subroutine HdfClose

!==============================================================================
!     Read (lwrite=.false.) or write one dataset of nd dimensions and
!     size dims, of which this process holds cnt points after skipping
!     off points in each direction. cnt may be zero.
!     newfile=.true. creates (or truncates) the file; otherwise a written
!     dataset is added to an existing file.
!     Collective: every process must call it. A missing file or dataset,
!     or one of another size, stops the run with a message.

      subroutine HdfSlab(lwrite,newfile,filnam,dsetname,nd,dims,cnt, &
                         off,ntot,var)
                         use precision_mod, only: dp
      use mpih
      use hdf5
      implicit none
      logical, intent(in) :: lwrite,newfile
      character(*), intent(in) :: filnam,dsetname
      integer, intent(in) :: nd,dims(nd),cnt(nd),off(nd),ntot
      real(dp), intent(inout) :: var(ntot)
      integer :: hdf_error,rank
      integer(HID_T) :: file_id,filespace,memspace,dset,plist_id
      integer(HSIZE_T) :: hdims(nd),hcnt(nd),fdims(7),maxd(7),lens(1)
      integer(HSSIZE_T) :: hoff(nd)

      hdims = dims
      hcnt = cnt
      hoff = off
      lens(1) = ntot

      call h5pcreate_f(H5P_FILE_ACCESS_F,plist_id,hdf_error)
      call h5pset_fapl_mpio_f(plist_id,MPI_COMM_WORLD,MPI_INFO_NULL, &
                              hdf_error)
      if(newfile) then
        call h5fcreate_f(filnam,H5F_ACC_TRUNC_F,file_id,hdf_error, &
                         access_prp=plist_id)
      else if(lwrite) then
        call h5fopen_f(filnam,H5F_ACC_RDWR_F,file_id,hdf_error, &
                       access_prp=plist_id)
      else
        call h5fopen_f(filnam,H5F_ACC_RDONLY_F,file_id,hdf_error, &
                       access_prp=plist_id)
      endif
      if(hdf_error.lt.0) call HdfFail('cannot open')
      call h5pclose_f(plist_id,hdf_error)

      if(lwrite) then
        call h5screate_simple_f(nd,hdims,filespace,hdf_error)
        call h5dcreate_f(file_id,dsetname,H5T_NATIVE_DOUBLE, &
                         filespace,dset,hdf_error)
        if(hdf_error.lt.0) call HdfFail('cannot create the dataset in')
      else
        call h5dopen_f(file_id,dsetname,dset,hdf_error)
        if(hdf_error.lt.0) call HdfFail('dataset not found in')
        call h5dget_space_f(dset,filespace,hdf_error)
        call h5sget_simple_extent_ndims_f(filespace,rank,hdf_error)
        if(rank.ne.nd) call HdfFail('wrong dimensions in')
        call h5sget_simple_extent_dims_f(filespace,fdims(1:nd), &
                                         maxd(1:nd),hdf_error)
        if(any(fdims(1:nd).ne.hdims)) call HdfFail('wrong size in')
      endif

      call h5screate_simple_f(nd,max(hcnt,1_HSIZE_T),memspace,hdf_error)
      if(ntot.gt.0) then
        call h5sselect_hyperslab_f(filespace,H5S_SELECT_SET_F, &
                                   hoff,hcnt,hdf_error)
      else
        call h5sselect_none_f(filespace,hdf_error)
        call h5sselect_none_f(memspace,hdf_error)
      endif
      call h5pcreate_f(H5P_DATASET_XFER_F,plist_id,hdf_error)
      call h5pset_dxpl_mpio_f(plist_id,H5FD_MPIO_COLLECTIVE_F,hdf_error)
      if(lwrite) then
        call h5dwrite_f(dset,H5T_NATIVE_DOUBLE,var,lens,hdf_error, &
             file_space_id=filespace,mem_space_id=memspace, &
             xfer_prp=plist_id)
      else
        call h5dread_f(dset,H5T_NATIVE_DOUBLE,var,lens,hdf_error, &
             file_space_id=filespace,mem_space_id=memspace, &
             xfer_prp=plist_id)
      endif
      if(hdf_error.lt.0) call HdfFail('cannot read or write')

      call h5pclose_f(plist_id,hdf_error)
      call h5sclose_f(memspace,hdf_error)
      call h5sclose_f(filespace,hdf_error)
      call h5dclose_f(dset,hdf_error)
      call h5fclose_f(file_id,hdf_error)

      contains

      subroutine HdfFail(text)
      character(*), intent(in) :: text
      if(myid.eq.0) write(6,*) 'HDF5 error: ',text,' ',filnam, &
                               ', dataset ',dsetname
      call MpiAbort
      end subroutine HdfFail

      end subroutine HdfSlab

!==============================================================================
!     Create an empty file (serial)

      subroutine HdfCreateFile(filnam)
      use mpih
      use hdf5
      implicit none
      character(*), intent(in) :: filnam
      integer :: hdf_error
      integer(HID_T) :: file_id
      call h5fcreate_f(filnam,H5F_ACC_TRUNC_F,file_id,hdf_error)
      if(hdf_error.lt.0) then
        write(6,*) "HDF5 error: cannot create ",filnam, &
          " (does its folder exist?)"
        flush(6)
        call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      endif
      call h5fclose_f(file_id,hdf_error)
      end subroutine HdfCreateFile

!==============================================================================
!     Add a 1D or 2D array of n1d*n2d values to an existing file (serial);
!     n2d = 0 writes a 1D dataset

      subroutine HdfWriteReal1D(filnam,dsetname,n1d,n2d,var)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character(*), intent(in) :: filnam,dsetname
      integer, intent(in) :: n1d,n2d
      real(dp), intent(in) :: var(n1d*max(n2d,1))
      integer :: hdf_error,nd
      integer(HID_T) :: file_id,space,dset
      integer(HSIZE_T) :: dims(2),lens(1)

      nd = 1
      if(n2d.gt.0) nd = 2
      dims(1) = n1d
      dims(2) = max(n2d,1)
      lens(1) = n1d*max(n2d,1)
      call h5fopen_f(filnam,H5F_ACC_RDWR_F,file_id,hdf_error)
      call h5screate_simple_f(nd,dims,space,hdf_error)
      call h5dcreate_f(file_id,dsetname,H5T_NATIVE_DOUBLE,space,dset, &
                       hdf_error)
      call h5dwrite_f(dset,H5T_NATIVE_DOUBLE,var,lens,hdf_error)
      call h5dclose_f(dset,hdf_error)
      call h5sclose_f(space,hdf_error)
      call h5fclose_f(file_id,hdf_error)
      end subroutine HdfWriteReal1D

      subroutine HdfWriteScalar(filnam,dsetname,var)
      use precision_mod, only: dp
      implicit none
      character(*), intent(in) :: filnam,dsetname
      real(dp), intent(in) :: var
      real(dp) :: buf(1)
      buf(1) = var
      call HdfWriteReal1D(filnam,dsetname,1,0,buf)
      end subroutine HdfWriteScalar

!==============================================================================
!     Write or read a single integer (serial)

      subroutine HdfWriteInt(filnam,dsetname,ivar)
      use hdf5
      implicit none
      character(*), intent(in) :: filnam,dsetname
      integer, intent(in) :: ivar
      integer :: hdf_error,ibuf(1)
      integer(HID_T) :: file_id,space,dset
      integer(HSIZE_T) :: dims(1)

      dims(1) = 1
      ibuf(1) = ivar
      call h5fopen_f(filnam,H5F_ACC_RDWR_F,file_id,hdf_error)
      call h5screate_simple_f(1,dims,space,hdf_error)
      call h5dcreate_f(file_id,dsetname,H5T_NATIVE_INTEGER,space,dset, &
                       hdf_error)
      call h5dwrite_f(dset,H5T_NATIVE_INTEGER,ibuf,dims,hdf_error)
      call h5dclose_f(dset,hdf_error)
      call h5sclose_f(space,hdf_error)
      call h5fclose_f(file_id,hdf_error)
      end subroutine HdfWriteInt

      subroutine HdfReadInt(filnam,dsetname,ivar)
      use hdf5
      implicit none
      character(*), intent(in) :: filnam,dsetname
      integer, intent(out) :: ivar
      integer :: hdf_error,ibuf(1)
      integer(HID_T) :: file_id,dset
      integer(HSIZE_T) :: dims(1)

      dims(1) = 1
      ibuf(1) = 0
      call h5fopen_f(filnam,H5F_ACC_RDONLY_F,file_id,hdf_error)
      call h5dopen_f(file_id,dsetname,dset,hdf_error)
      call h5dread_f(dset,H5T_NATIVE_INTEGER,ibuf,dims,hdf_error)
      call h5dclose_f(dset,hdf_error)
      call h5fclose_f(file_id,hdf_error)
      ivar = ibuf(1)
      end subroutine HdfReadInt
