      subroutine stst2
#ifdef STATS2
      use param
      use local_arrays, only: dens,q1,q2,q3
      use mpih
      use mpi_param
      use stat2_param
      integer :: i,j,k
      real :: q3cc(n1m,n2m)
      character*70 :: filnam


!EP   Dens axial cut, all processes call
      call densaxcut

!EP   Slabs
!EP   cell center only q3

      if(myid.eq.idslab1) then
!$OMP  PARALLEL DO DEFAULT(SHARED)
!$OMP$ PRIVATE(i,j)
         do j=1,n2m
          do i=1,n1m
           q3cc(i,j) = (q3(i,j,kslab1)+q3(i,j,kslab1+1))*0.5
          enddo
         enddo
!$OMP  END PARALLEL DO
      filnam="slab1q1_"
      call dump2dslab(q1(1,1,kslab1),filnam)
      filnam="slab1q2_"
      call dump2dslab(q2(1,1,kslab1),filnam)
      filnam="slab1q3_"
      call dump2dslab(q3cc(1,1),filnam)
      filnam="slab1dens_"
      call dump2dslab(dens(1,1,kslab1),filnam)
      endif

      if(myid.eq.idslab2) then
      write(46,321) time, 
     & (dens(nint(i*0.05*n1m),jprobe3,kslab2), i=1,20),
     & (q1(nint(i*0.05*n1m),jprobe3,kslab2), i=1,20),
     & (q2(nint(i*0.05*n1m),jprobe3,kslab2), i=1,20),
     & (q3(nint(i*0.05*n1m),jprobe3,kslab2), i=1,20)
321   format(81(2x,e13.5))
      endif

      if(myid.eq.idslab3) then
      filnam="slab3dens_"
      call dump2dslab(dens(1,1,kslab3),filnam)
      endif

      if(myid.eq.idslab4) then
      write(47,322) time, 
     & (dens(nint(i*0.05*n1m),jprobe3,kslab4), i=1,20),
     & (q1(nint(i*0.05*n1m),jprobe3,kslab4), i=1,20),
     & (q2(nint(i*0.05*n1m),jprobe3,kslab4), i=1,20),
     & (q3(nint(i*0.05*n1m),jprobe3,kslab4), i=1,20)
322   format(81(2x,e13.5))
      endif

      if(myid.eq.idslab5) then
      filnam="slab5dens_"
      call dump2dslab(dens(1,1,kslab5),filnam)
      endif

!EP   Probes, output dens (and q3?)
      if(myid.eq.idprobe1) then
      write(44,323) time, dens(1,jprobe1,kprobe1)
     & ,dens(1,jprobe2,kprobe1),dens(1,jprobe3,kprobe1)
     & ,q3(1,jprobe1,kprobe1)
     & ,q3(1,jprobe2,kprobe1),q3(1,jprobe3,kprobe1)
323   format(81(2x,e13.5))
      endif
      if(myid.eq.idprobe2) then
      write(45,324) time, dens(1,jprobe1,kprobe2)
     & ,dens(1,jprobe2,kprobe2),dens(1,jprobe3,kprobe2)
     & ,q3(1,jprobe1,kprobe2)
     & ,q3(1,jprobe2,kprobe2),q3(1,jprobe3,kprobe2)
324   format(81(2x,e13.5))
      endif
#endif
      return
      end subroutine stst2

      subroutine initstst2
#ifdef STATS2
      use param
      use mpih
      use mpi_param
      use stat2_param
      integer,dimension(0:numtasks-1) :: ksd,ked,cod
      integer :: i,k,j
      character(len=4) :: dummy

!EP   Read from stst2.in
      
      open(unit=19,file='stst2.in',status='old')
        read(19,301) dummy
        read(19,*) probez1,probez2
        read(19,301) dummy
        read(19,*) prober1,prober2,prober3
        read(19,301) dummy
        read(19,*) slabdumpz
301     format(a4)                
      close(19)

!EP   Compute which processes perform the statistics
      idprobe1=-1
      idprobe2=-1
      idslab1=-1
      idslab2=-1
      idslab3=0
      idslab4=-1
      idslab5=numtasks-1
      kslab3 = 1
      kslab5 = n3m
      
      do i=0,numtasks-1
      call block(n3m, numtasks, i, ksd(i), ked(i), cod)
      enddo
      do i=0,numtasks-1
        do k=ksd(i),ked(i)
          zmloc=zm(k)
          if(zmloc.gt.probez1.and.idprobe1.eq.-1) then
           idprobe1 = i
           kprobe1 = k
          endif
          if(zmloc.gt.probez2.and.idprobe2.eq.-1) then
           idprobe2 = i
           kprobe2 = k
          endif
          if(zmloc.gt.slabdumpz.and.idslab4.eq.-1) then
           idslab4 = i
           kslab4 = k
          endif
          if(zmloc.gt.alx3-slabdumpz.and.idslab2.eq.-1) then
           idslab2 = i
           kslab2 = k
          endif
          if(zmloc.gt.alx3*0.5.and.idslab1.eq.-1) then
           idslab1 = i
           kslab1 = k
          endif
        enddo
      enddo

      do j=1,n2m
        rmloc=rm(j)
        if(rmloc.gt.prober1) then
          jprobe1=j
         exit
        endif
      enddo
      do j=1,n2m
        rmloc=rm(j)
        if(rmloc.gt.prober2) then
          jprobe2=j
         exit
        endif
      enddo
      do j=1,n2m
        rmloc=rm(j)
        if(rmloc.gt.prober3) then
          jprobe3=j
         exit
        endif
      enddo

!EP   Write probe and slab locations
      
      open(unit=23,file='stst2locs.out',status='unknown')
        rewind(23)
        write(23,*) kprobe1,kprobe2
        write(23,*) kslab1,kslab2,kslab3,kslab4,kslab5
        write(23,*) jprobe1,jprobe2,jprobe3
        write(23,*) n2m/2
        write(23,*) (nint(i*0.05*n1m),i=1,20)
      close(23)

#endif
      return
      end subroutine initstst2
      
      subroutine dump2dslab(var,filnam)
#ifdef STATS2
      USE param
      USE hdf5
      use mpih

      IMPLICIT none

      real, intent(in) :: var(1:n1,1:n2)

      integer :: hdf_error
      integer(HID_T) :: file_id
      integer(HID_T) :: filespace

      integer(HID_T) :: dset_var

      integer(HSIZE_T) :: dims(2)
      integer(HSIZE_T) :: dims2(1)

      integer :: ndims

      real :: tprfi
      integer :: itime

      character*70,intent(in) :: filnam
      character*70 :: namfile
      character*8 :: ipfi


      ndims=2

!RO   File writing part

      tprfi = 1/tframe
      itime=nint(time*tprfi)
      write(ipfi,82)itime
   82 format(i8.8)

      namfile=trim('stst2/'//trim(filnam)//ipfi//'.h5')

!RO   Sort out MPI definitions and open file

      call h5fcreate_f(namfile, H5F_ACC_TRUNC_F, file_id, hdf_error)

!RO   Create dataspace

      dims(1)=n1m
      dims(2)=n2m
      call h5screate_simple_f(ndims, dims, 
     &                        filespace, hdf_error)
         

!RO   Create the dataset with default properties.
      call h5dcreate_f(file_id, 'var', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_var, hdf_error)

!RO   Select hyperslab  and then write it
       call h5dwrite_f(dset_var, H5T_NATIVE_DOUBLE,
     &   var(1:n1m,1:n2m), dims, 
     &   hdf_error)

!RO   Close properties and file

      call h5dclose_f(dset_var, hdf_error)
      call h5sclose_f(filespace, hdf_error)

      dims2(1) = 1

!EP   Write time
      call h5screate_simple_f(1, dims2, filespace, hdf_error)

      call h5dcreate_f(file_id, 'time', H5T_NATIVE_DOUBLE,
     &                filespace, dset_var, hdf_error)

      call h5dwrite_f(dset_var, H5T_NATIVE_DOUBLE, time,
     &       dims2,hdf_error)

      call h5dclose_f(dset_var, hdf_error)

      call h5sclose_f(filespace, hdf_error)
      call h5fclose_f(file_id, hdf_error)
#endif
      return                                                          
      end subroutine dump2dslab

c***********************************************************************
      subroutine densaxcut
#ifdef STATS2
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

      filnam1='stst2/densaxcut'//ipfi//'.h5'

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

!RO   Create dataset on file

      call h5dcreate_f(file_derp, 'dens_2', H5T_NATIVE_DOUBLE,
     &                filespace, dset_dens2, hdf_error)

!EP   DENS
      call h5dget_space_f(dset_dens1, slabspace, hdf_error)

      call h5sselect_hyperslab_f(slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_dens1, H5T_NATIVE_DOUBLE,
     &   dens(n1m,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

      call h5dget_space_f(dset_dens2, slabspace, hdf_error)

      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)

      call h5dwrite_f(dset_dens2, H5T_NATIVE_DOUBLE,
     &   dens(n1m/2,1:n2m,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = slab_plist)

      call h5dclose_f(dset_dens1, hdf_error)
      call h5dclose_f(dset_dens2, hdf_error)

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

