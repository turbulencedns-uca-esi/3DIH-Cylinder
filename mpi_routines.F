c===============================================
!     subroutine block(n1, n2, nprocs, irank, ista, iend)
!     implicit none
!     integer :: n1, n2, nprocs, irank, ista, iend
!     integer :: iwork1, iwork2
!     iwork1 = (n2 - n1 + 1) / nprocs
!     iwork2 = MOD(n2 - n1 + 1, nprocs)
!     ista = irank * iwork1 + n1 + MIN(irank, iwork2)
!     iend = ista + iwork1 - 1
!     if (iwork2 > irank) iend = iend + 1
!     end subroutine block
      subroutine block(n, p, irank, istart, iend, blcsz)
      implicit none
      integer,intent(in) :: n,p,irank
      integer,intent(out) :: istart,iend
      integer :: i
      integer,dimension(0:p-1),intent(out) :: blcsz
      
      do i=0,p-1
      blcsz(i) = floor(real((n+p-i-1)/p))
      enddo
      istart = sum(blcsz(0:irank))-blcsz(irank)+1
      iend = istart+blcsz(irank)-1

      end subroutine block
c=================================================           
      subroutine mpi_workdistribution
      use param
      use mpih 
      use mpi_param
      implicit none
      integer :: i
      

      if(.not. allocated(counti)) allocate(counti(0:numtasks-1))
      if(.not. allocated(countj)) allocate(countj(0:numtasks-1))
      if(.not. allocated(countk)) allocate(countk(0:numtasks-1))

      n1p=n1m+2
      call block(n1+1, numtasks, myid, istart, iend, counti)
      di=iend-istart+1
      
      call block(n2m, numtasks, myid, jstart, jend, countj)
      dj=jend-jstart+1
      
      call block(n3m, numtasks, myid, kstart, kend, countk)
      dk=kend-kstart+1

      if( di .lt. 1 ) then            
       write(6,*)'process ',myid,' has work load <1 cell in i direction'
       write(6,*)"Check grid dimensions and number of processes"
       
       call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif

      if( dj .lt. 1 ) then            
       write(6,*)'process ',myid,' has work load <1 cell in j direction'
       write(6,*)"Check grid dimensions and number of processes"
       
       call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
    
      if( dk .lt. 1 ) then            
       write(6,*)'process ',myid,' has work load <1 cell in k direction'
       write(6,*)"Check grid dimensions and number of processes"
       
       call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
  
      if(.not. allocated(offseti)) allocate(offseti(0:numtasks-1))
      if(.not. allocated(offsetj)) allocate(offsetj(0:numtasks-1))
      if(.not. allocated(offsetk)) allocate(offsetk(0:numtasks-1))
      
      offseti(:)=0
      offsetj(:)=0
      offsetk(:)=0
      do i=1,numtasks-1
        offseti(i)= offseti(i-1) + counti(i-1)
        offsetj(i)= offsetj(i-1) + countj(i-1)
        offsetk(i)= offsetk(i-1) + countk(i-1)
      end do
      
      !-------For MPI-IO--------------------------------
      mydata= n1*n2*dk
      if(myid .eq. numtasks-1) mydata =n1*n2*(dk+1)
      
      if(.not. allocated(countf)) allocate(countf(0:numtasks-1))
      if(.not. allocated(offsetf)) allocate(offsetf(0:numtasks-1))
       
      call MPI_ALLGATHER(mydata, 1, MPI_INTEGER, countf, 1, MPI_INTEGER,
     & MPI_COMM_WORLD,ierr)
    
      offsetf(:)=0
      do i=1,numtasks-1
        offsetf(i)= offsetf(i-1) + countf(i-1)
      end do
      
      !------------------------------------------------
      
      end subroutine mpi_workdistribution 
c===============================================
      subroutine update_both_ghosts(n1,n2,q1)
      use mpih
      use mpi_param, only: kstart,kend,dk
      implicit none
      real, allocatable, dimension(:,:,:) :: q1
      integer :: n1,n2
      integer :: mydata
      integer :: my_down, my_up,tag
      
      mydata= n1*n2
      
      my_down=myid-1
      
      my_up=myid+1

      if(myid .eq. 0) my_down=MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up=MPI_PROC_NULL

      !write(*,*)"down,center,up",my_down,myid,my_up
      
      tag=1
      call MPI_ISEND(q1(1,1,kend), mydata, MDP,
     & my_up,tag,MPI_COMM_WORLD,req(1),ierr)
      
      call MPI_ISEND(q1(1,1,kstart), mydata,  MDP,
     & my_down,tag,MPI_COMM_WORLD,req(2), ierr)
     
      call MPI_IRECV(q1(1,1,kstart-1), mydata,  MDP, 
     & my_down,tag,MPI_COMM_WORLD,req(3),ierr)
     
      call MPI_IRECV(q1(1,1,kend+1), mydata,  MDP,
     & my_up, tag,MPI_COMM_WORLD,req(4),ierr)
     
      call MPI_Waitall(4,req,status,ierr)

      end subroutine update_both_ghosts
c=========================================
      subroutine update_upper_ghost(n1,n2,q1)
      use mpih
      use mpi_param, only: kstart,kend,dk
      implicit none
      real, allocatable, dimension(:,:,:) :: q1
      integer :: n1,n2
      integer :: mydata
      integer :: my_down, my_up,tag
       
      mydata= n1*n2
      
      my_down= myid-1
      
      my_up= myid+1

      if(myid .eq. 0) my_down= MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up= MPI_PROC_NULL
     
      !write(*,*)"down,center,up",my_down,myid,my_up
      
      tag=1
      
      call MPI_ISEND(q1(1,1,kstart), mydata, MDP,
     & my_down, tag, MPI_COMM_WORLD, req(1), ierr)
      
      call MPI_IRECV(q1(1,1,kend+1), mydata, MDP,
     & my_up,tag, MPI_COMM_WORLD, req(2), ierr)
       
      call MPI_Waitall(2,req,status,ierr)
     
      end subroutine update_upper_ghost
c=========================================
      subroutine update_lower_ghost(n1,n2,q1)
      use mpih
      use mpi_param, only: kstart,kend,dk
      implicit none
      real, allocatable, dimension(:,:,:) :: q1
      integer :: n1,n2
      integer :: mydata
      integer :: my_down, my_up,tag
       
      mydata= n1*n2
      
      my_down= myid-1
      
      my_up= myid+1

      if(myid .eq. 0) my_down= MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up= MPI_PROC_NULL
      
      !write(*,*)"down,center,up",my_down,myid,my_up
      
      tag=1
      
      call MPI_ISEND(q1(1,1,kend), mydata,  MDP,
     & my_up, tag, MPI_COMM_WORLD, req(1), ierr)
      
      call MPI_IRECV(q1(1,1,kstart-1), mydata,  MDP,
     & my_down,tag, MPI_COMM_WORLD, req(2), ierr)
       
      call MPI_Waitall(2,req,status,ierr)
     
      end subroutine update_lower_ghost
c==============================================
      subroutine mem_alloc
      use mpih
      use param, only: n1,n2
      use mpi_param
      use local_arrays
      implicit none
      integer :: merr
      
      !-------------------------------------------------
      ! Arrays with ghost cells
      !-------------------------------------------------
      allocate(q1(1:n1,1:n2,kstart-1:kend+1), stat=merr)
      
      if(merr .ne. 0) then
        write(6,*)"process  ",myid," failed to allocate memory for q1"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif 
      !-------------------------------------------------
      allocate(q2(1:n1,1:n2,kstart-1:kend+1), stat=merr)
      
      if(merr .ne. 0) then
        write(6,*)"process  ",myid," failed to allocate memory for q2"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif 
      !-------------------------------------------------
      allocate(q3(1:n1,1:n2,kstart-1:kend+1), stat=merr)
      
      if(merr .ne. 0) then
        write(6,*)"process  ",myid," failed to allocate memory for q3"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif 
      !------------------------------------------------
      allocate(dq(1:n1,1:n2,kstart-1:kend), stat=merr)
      
      if(merr .ne. 0) then
        write(6,*)"process  ",myid," failed to allocate memory for dq"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif 
      !-----------------------------------------------
      allocate(pr(1:n1,1:n2,kstart-1:kend), stat=merr)
      
      if(merr .ne. 0) then
        write(6,*)"process  ",myid," failed to allocate memory for pr"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif 
      !---------------------------------------------------
      allocate(dens(1:n1,1:n2,kstart-1:kend+1), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for dens"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif  
      !----------------------------------------------------
      allocate(dph(1:n1+1,1:n2,kstart-1:kend+1), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for dph"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      !-----------------------------------------------
      ! Arrays without ghost cells
      !-----------------------------------------------
      allocate(rhs(1:n1,1:n2,kstart:kend), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for rhs"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      !-----------------------------------------------
      allocate(ru1(1:n1,1:n2,kstart:kend), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for ru1"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      !-----------------------------------------------
      allocate(ru2(1:n1,1:n2,kstart:kend), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for ru2"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      !----------------------------------------------
      allocate(ru3(1:n1,1:n2,kstart:kend), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for ru3"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      !-----------------------------------------------
      allocate(qcap(1:n1,1:n2,kstart:kend), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for qcap"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      !----------------------------------------------
      allocate(hro(1:n1,1:n2,kstart:kend), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for rho"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      !------------------------------------------------
      allocate(ruro(1:n1,1:n2,kstart:kend), stat=merr)
      
      if(merr .ne. 0) then
      write(6,*)"process  ",myid," failed to allocate memory for ruro"
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr )
      endif
      
          
      end subroutine mem_alloc

c==================================================      
      
      subroutine mem_dealloc
      use local_arrays
      use mpi_param
      implicit none
      
      if(allocated(q1)) deallocate(q1)
      if(allocated(q2)) deallocate(q2)
      if(allocated(q3)) deallocate(q3)
      
      if(allocated(dq)) deallocate(dq)
      if(allocated(qcap)) deallocate(qcap)
      
      if(allocated(dens)) deallocate(dens)
      if(allocated(pr)) deallocate(pr)
      if(allocated(hro)) deallocate(hro)
      
      if(allocated(rhs)) deallocate(rhs)
      
      if(allocated(dph)) deallocate(dph)
      
      if(allocated(ru1)) deallocate(ru1)
      if(allocated(ru2)) deallocate(ru2)
      if(allocated(ru3)) deallocate(ru3)
      
      if(allocated(ruro)) deallocate(ruro)
      
      !---------------------------------------
      if(allocated(counti)) deallocate(counti)
      if(allocated(countj)) deallocate(countj)
      if(allocated(countk)) deallocate(countk)
      
      if(allocated(offseti)) deallocate(offseti)
      if(allocated(offsetj)) deallocate(offsetj)
      if(allocated(offsetk)) deallocate(offsetk)
      
      if(allocated(countf)) deallocate(countf)
      
      if(allocated(offsetf)) deallocate(offsetf)
      
    
      end subroutine mem_dealloc
c================================================
      subroutine mpi_write_continua
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: dens,q2,q3,q1
      use hdf5
      implicit none

      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HID_T) :: dset_q1
      integer(HID_T) :: dset_q2
      integer(HID_T) :: dset_q3
      integer(HID_T) :: dset_dens

      integer(HSIZE_T) :: dims(3)

      integer(HID_T) :: plist_id
      integer(HSIZE_T), dimension(3) :: data_count  
      integer(HSSIZE_T), dimension(3) :: data_offset 

      integer :: comm, info
      integer :: ndims

      character*30 filnam1,filnam2,filnam3,filnam4

!RO   Sort out MPI definitions

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!RO   Form the name of the file

      filnam1 = 'continua_dens.h5'
      filnam2 = 'continua_q1.h5'
      filnam3 = 'continua_q2.h5'
      filnam4 = 'continua_q3.h5'

!RO   Set offsets and element counts
   
      ndims = 3

      dims(1)=n1
      dims(2)=n2
      dims(3)=n3m

      call h5screate_simple_f(ndims, dims, 
     &                        filespace, hdf_error)

      data_count(1) = n1
      data_count(2) = n2
      data_count(3) = kend-kstart+1

      data_offset(1) = 0
      data_offset(2) = 0
      data_offset(3) = kstart-1

!EP   dens

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam1, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'dens', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_dens, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_dens, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_dens, H5T_NATIVE_DOUBLE,
     &   dens(1:n1,1:n2,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_dens, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP   q1

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam2, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'Vth', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q1, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_q1, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q1, H5T_NATIVE_DOUBLE,
     &   q1(1:n1,1:n2,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_q1, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP   q2

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam3, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'Vr', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q2, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_q2, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q2, H5T_NATIVE_DOUBLE,
     &   q2(1:n1,1:n2,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_q2, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

!EP   q3

      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fcreate_f(filnam4, H5F_ACC_TRUNC_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5pclose_f(plist_id, hdf_error)

      call h5dcreate_f(file_id, 'Vz', H5T_NATIVE_DOUBLE,
     &                filespace,
     &                dset_q3, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_q3, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dwrite_f(dset_q3, H5T_NATIVE_DOUBLE,
     &   q3(1:n1,1:n2,kstart:kend), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_q3, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

      if (myid .eq. 0) then
       open(13,file='continua_grid.dat',status='unknown')
       rewind(13)                                                      
       write(13,*) n1,n2,n3
       write(13,*) rext,time
       write(13,*) istr,str
       write(13,*) istr3,str3
       close(13)
      endif
      
      end subroutine mpi_write_continua
      
c================================================
      
      subroutine mpi_read_continua(n1o,n2o,n3o,ks,ke,intvar,qua)
      use mpih
      use param
      use hdf5
      implicit none
      integer, intent(in) :: ks,ke,n2o,n1o,n3o
      real, dimension(1:n1o,1:n2o,ks-1:ke+1)::qua

      integer hdf_error

      integer(HID_T) :: file_id
      integer(HID_T) :: filespace
      integer(HID_T) :: slabspace
      integer(HID_T) :: memspace

      integer(HID_T) :: dset_qua

      integer(HSIZE_T) :: dims(3)

      integer(HID_T) :: plist_id
      integer(HSIZE_T), dimension(3) :: data_count  
      integer(HSSIZE_T), dimension(3) :: data_offset 

      integer :: comm, info
      integer :: ndims

      integer, intent(in) :: intvar
      character*70 :: filnam1
      character*10 :: dsetname

      write(*,*) ks,ke

      comm = MPI_COMM_WORLD
      info = MPI_INFO_NULL

!EP   Select file and dataset based on intvar

      select case (intvar)
        case (1)
          dsetname = trim('Vth')
          filnam1 = trim('continua_q1.h5')
        case (2)
          dsetname = trim('Vr')
          filnam1 = trim('continua_q2.h5')
        case (3)
          dsetname = trim('Vz')
          filnam1 = trim('continua_q3.h5')
        case (4)
          dsetname = trim('dens')
          filnam1 = trim('continua_dens.h5')
      end select

!RO   Set offsets and element counts
   
      ndims = 3

      dims(1)=n1o
      dims(2)=n2o
      dims(3)=n3o-1

      data_count(1) = n1o
      data_count(2) = n2o
      data_count(3) = ke-ks+1

      data_offset(1) = 0
      data_offset(2) = 0
      data_offset(3) = ks-1


      call h5pcreate_f(H5P_FILE_ACCESS_F, plist_id,
     %    hdf_error)

      call h5pset_fapl_mpio_f(plist_id, comm, info,
     &  hdf_error)

      call h5fopen_f(filnam1, H5F_ACC_RDONLY_F, file_id,
     & hdf_error, access_prp=plist_id)

      call h5dopen_f(file_id, dsetname,
     &                dset_qua, hdf_error)

      call h5screate_simple_f(ndims, data_count, memspace, hdf_error) 

      call h5dget_space_f(dset_qua, slabspace, hdf_error)
      call h5sselect_hyperslab_f (slabspace, H5S_SELECT_SET_F,
     &                      data_offset, data_count, hdf_error)
      call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, hdf_error) 
      call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F,
     &                        hdf_error)
       call h5dread_f(dset_qua, H5T_NATIVE_DOUBLE,
     &   qua(1:n1o,1:n2o,ks:ke), dims, 
     &   hdf_error, file_space_id = slabspace, mem_space_id = memspace, 
     &   xfer_prp = plist_id)
      call h5pclose_f(plist_id, hdf_error)

      call h5dclose_f(dset_qua, hdf_error)

      call h5sclose_f(memspace, hdf_error)
      call h5fclose_f(file_id, hdf_error)

      end subroutine mpi_read_continua
c=====================================================================
      subroutine mpi_write_snapshot(file1)
      use param
      use mpih
      use mpi_param, only: kstart,kend, dk, offsetk
      use local_arrays, only: dens,q1,q3
      implicit none
      character(len=72) :: file1
      integer :: fileinfo, mode, fh
      integer :: array_size,my_array, cplane
      integer :: hs1,hs2
      parameter(hs1=4, hs2=3)
      integer, dimension(1:hs1) :: h1
      real, dimension(1:hs2)    :: h2
      !-------------------------------------
      !=====================================      
      h1(1)=n1
      h1(2)=n2
      h1(3)=n3
      h1(4)=lamb
      
      h2(1)= epsil
      h2(2)= re
      h2(3)= time
      !=====================================
      
      array_size=n1*n2*n3
      
      my_array=dk*n1*n2
      if(myid .eq. numtasks-1) my_array =(dk+1) *n1*n2
      
      cplane=n1*n2
      
      !write(*,*) array_size,my_array
   
      !-----------------------------
    
      mode = IOR(MPI_MODE_RDWR,MPI_MODE_CREATE)

      call MPI_INFO_CREATE(fileinfo, ierr)
      

      call MPI_File_open(MPI_COMM_WORLD, file1, 
     & mode, fileinfo, fh, ierr)
     
      if( ierr .ne. 0) then
        write(6,*)"process ", myid, " failed to open the file ", file1
      endif
     
      !--------------------------------------------------------
      
      disp =0
      
      call MPI_File_set_view(fh, disp, MDP,
     & MDP, 'native', fileinfo, ierr)
     
      offset=0
     
      if(myid .eq. master) then
     
        call MPI_File_write_at(fh, offset, h1, hs1,
     &                         MPI_INTEGER, status, ierr)
     
      endif

      !--------------------------------------------------------------
      
      disp= disp+ hs1*sizeof(h1(1))
      
      !write(*,*)"disp", disp
      
      call MPI_File_set_view(fh, disp, MDP,
     & MDP, 'native', fileinfo, ierr)
     
      offset=0
     
      if(myid .eq. master) then
      
        call MPI_File_write_at(fh, offset, h2, hs2, MDP, status, ierr)
      
      endif
      !--------------------------------------------------------------
      
      disp =  disp + hs2* sizeof(h2(1))
      
      !write(*,*)"disp", disp
      
      call MPI_File_set_view(fh, disp, MDP,
     & MDP, 'native', fileinfo, ierr)
           
      offset=offsetk(myid)*cplane 
        
      call MPI_File_write_at(fh, offset, dens(1,1,kstart), my_array,
     & MDP, status, ierr)
      
      !---------------------------------------------------
      
      disp =  disp + array_size * sizeof(dens(1,1,kstart))
           
      !write(*,*)"disp", disp
      
      call MPI_File_set_view(fh, disp, MDP,
     & MDP, 'native', fileinfo, ierr)
     
      offset=offsetk(myid)*cplane 
        
      call MPI_File_write_at(fh, offset, q1(1,1,kstart), my_array,
     & MDP, status, ierr)
      
      !------------------------------------------------------
      
      disp =  disp + array_size * sizeof(q1(1,1,kstart))
           
      !write(*,*)"disp", disp
      
      call MPI_File_set_view(fh, disp, MDP,
     & MDP, 'native', fileinfo, ierr)
     
      offset=offsetk(myid)*cplane 
        
      call MPI_File_write_at(fh, offset, q3(1,1,kstart), my_array,
     & MDP, status, ierr)
      
      !==================================================
      !disp =  disp + array_size * sizeof(q3(1,1,kstart))
     
      call MPI_File_close(fh, ierr)
      
      
      end subroutine mpi_write_snapshot
c======================================================================

      subroutine test_write(n1,n2, k1,k2, aa ,filename)
      implicit none
      real, allocatable, dimension(:,:,:) :: aa
      character(72) :: filename
      integer :: n1,n2,k1,k2
      integer :: i,j,k
      
      open(unit=21,file=filename, status='unknown')
      
      do k=k1,k2
        do j=1,n2
          do i=1,n1
            write(21,*) aa(i,j,k)
          end do
        end do
      end do
      
      close(21)
      
      end subroutine test_write
      
      
      !----------------------------------------------------------
      subroutine test_writem(n1,n2, k1,k2, aa,bb,cc ,filename)
      implicit none
      real, allocatable, dimension(:,:,:) :: aa,bb,cc
      character(72) :: filename
      integer :: n1,n2,k1,k2
      integer :: i,j,k
      
      open(unit=21,file=filename, status='unknown')
      
      do k=k1,k2
        do j=1,n2
          do i=1,n1
            write(21,*) aa(i,j,k),bb(i,j,k),cc(i,j,k)
          end do
        end do
      end do
      
      close(21)
      
      end subroutine test_writem
      
      
      


