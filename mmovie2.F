c***********************************************************************
c                                                                      *
c  ***************************** subrout mkmov  ********************** *
c                                                                      *
c***********************************************************************
      subroutine mkmov

#ifdef MPI
      USE mpi_routines
      USE mympi_variables
#endif

#ifdef F90
      USE params
      IMPLICIT none
      integer ic,jc,kc,ip,kp,jp
      integer i,j,k
#ifdef MPI
      integer mpi_fh, amode, info
      integer (kind=MPI_OFFSET_KIND) offset
      integer mpi_amount, partial_offset, field_offset
#endif
#else
      include 'param.f'
#endif

      integer itime
      real vor(m2,m3)
      real vx(m2,m3)
      real vxv(3,m2,m3), vxh(3,m1,m2), vxr(3,m1,m3)
      character*70 namevec,namfi3,namfi4
      character*70 stringa
      character*5 ipfi
      integer n1pp, n2pp, n3pp
      real tprfi

#ifdef MPI
!RO   initialize file options
      amode=ior(MPI_MODE_WRONLY,MPI_MODE_CREATE)
      info=MPI_INFO_NULL

      call mympi_calc_boundaries(lowb_k,upb_k,1,m3m,1,n3m)
#endif

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     form the name of the file
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      tprfi = 100.
      itime=nint(time*tprfi)
      write(ipfi,82)itime
   98 format(i5.5)
   82 format(i5.5)

      ic=1
      ip=2
ccccc Interior domain      

#ifdef MPI
      do kc=lowb_k(myid),upb_k(myid)
#else
      do kc=1,n3m                                       
#endif
       kp=kpv(jc)     
       do jc=2,n2m   
        jp=jpv(jc)  
        vxv(1,jc,kc) = (q1(ic,jc,kc)+q1(ip,jc,kc))*0.5
        vxv(2,jc,kc) = (q2(ic,jc,kc)+q2(ip,jp,kc))*0.5/rm(jc)
        vxv(3,jc,kc) = (q3(ic,jc,kc)+q3(ip,jc,kc))*0.5
       end do
      end do

ccccc Points close to the inner and outer cylinder      
#ifdef MPI
      do kc=lowb_k(myid),upb_k(myid)
#else
      do kc=1,n3m
#endif
       vxv(1,1,kc)   = 0.
       vxv(1,n2,kc)  = 0.
       vxv(2,1,kc)   = 0.
       vxv(2,n2,kc)  = 0.
       vxv(3,1,kc)   = 0.
       vxv(3,n2,kc)  = 0.
      enddo
      
cccc  Copy data to assure periodic plotting in azimutal direction

!RO   This is not neccesary in the case of MPI due to the ghost zones

#ifndef MPI
      do jc=1,n2
      vxv(1,jc,n3)  = vxv(1,jc,1)
      vxv(2,jc,n3)  = vxv(2,jc,1)
      vxv(3,jc,n3)  = vxv(3,jc,1)
      enddo
#endif
    
#ifdef MPI

!RO   Write movie header data

      namfi3='fv'//ipfi//'MPIheader.dat'

      if (masterid == myid) then
       open(59,file=namfi3,status='unknown')
       rewind(59)
       write(59,*) n2,n3
       write(59,*) epsil,lamb,re,time 
       close(59)
      end if
         
!RO   Write movie data
      namfi3='fv'//ipfi//'.dat'

      mpi_amount=m2*(upb_k(myid)-lowb_k(myid)+1)*3
      partial_offset=(lowb_k(myid)-1)*m2*sizeof(time)*3

       call MPI_FILE_OPEN(MPI_COMM_WORLD,namfi3,amode, 
     %  MPI_INFO_NULL,mpi_fh,ierr)

       offset=partial_offset

       call MPI_FILE_SEEK(mpi_fh, offset, MPI_SEEK_SET, ierr)

       call MPI_FILE_WRITE(mpi_fh, 
     %   vxv(1:3,1:m2,lowb_k(myid):upb_k(myid)), mpi_amount,
     %   MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)

       call MPI_FILE_CLOSE(mpi_fh,ierr)

c      mpi_amount=m2*(upb_k(myid)-lowb_k(myid)+1)
c      partial_offset=(lowb_k(myid)-1)*m2*sizeof(time)
c      field_offset=m2*m3*sizeof(time)
c
c       call MPI_FILE_OPEN(MPI_COMM_WORLD,namfi3,amode, 
c     %  MPI_INFO_NULL,mpi_fh,ierr)
c
c       offset=partial_offset
c
c       call MPI_FILE_SEEK(mpi_fh, offset, MPI_SEEK_SET, ierr)
c
c       call MPI_FILE_WRITE(mpi_fh, 
c     %   vxv1(1:m2,lowb_k(myid):upb_k(myid)), mpi_amount,
c     %   MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
c
c       offset=partial_offset+field_offset
c
c       call MPI_FILE_SEEK(mpi_fh, offset, MPI_SEEK_SET, ierr)
c
c       call MPI_FILE_WRITE(mpi_fh, 
c     %   vxv2(1:m2,lowb_k(myid):upb_k(myid)), mpi_amount,
c     %   MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
c
c       offset=partial_offset+2*field_offset
c
c       call MPI_FILE_SEEK(mpi_fh, offset, MPI_SEEK_SET, ierr)
c
c       call MPI_FILE_WRITE(mpi_fh, 
c     %   vxv3(1:m2,lowb_k(myid):upb_k(myid)), mpi_amount,
c     %   MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
c
c       call MPI_FILE_CLOSE(mpi_fh,ierr)

!RO    Write header file for visit

       if (myid.eq.masterid) then

         namfi4='fv'//ipfi//'header.bov'
         open(59,file=namfi4,status='unknown',form='formatted')
         rewind(59)

         write(*,*) 'here'
         write(59,130) ipfi
         write(59,131) namfi3
         write(59,132) m2,m3
         write(*,*) 'here'
         write(59,*)'DATA_FORMAT: DOUBLE'
         write(*,*) 'here'
         write(59,*)'VARIABLE: q_primitive'
         write(59,*)'DATA_ENDIAN: BIG'
         write(59,134) rint, 0.
         write(59,135) rext-rint, alx3
         write(*,*) 'here'
  130    format('TIME: ',a5)
  131    format('DATA_FILE: ',a11)
  132    format('DATA_SIZE: ',i4,1x,i4)
  134    format('BLOCK_ORIGIN: ',f6.3,1x,f6.3)
  135    format('BRICK_SIZE: ',f6.3,1x,f6.3)

         close(59)
       end if


#else      
      namfi3='fv'//ipfi//'.dat'
      open(59,file=namfi3,status='unknown')
      rewind(59)
      write(59,*) n2,n3
      write(59,*) epsil,lamb,re,time 
      write(59,*) ((vxv(1,j,k),j=1,n2),k=1,n3)
      write(59,*) ((vxv(2,j,k),j=1,n2),k=1,n3)
      write(59,*) ((vxv(3,j,k),j=1,n2),k=1,n3)                  
      close(59)
#endif

      
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c    midheight horizontal plane
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      
      kc=n3m/2+1                                                     
      kp=kc+1

!RO   If MPI is activated, only one process will have this data, so
!RO   parallel IO is not required here. All processes will wait for 
!RO   responsible process to output

#ifdef MPI
      if ((kc.ge.lowb_k(myid)).and.(kc.le.upb_k(myid))) then
#endif

ccccc Interior domain      
      do jc=2,n2m                                                     
       jp=jpv(jc)    
       do ic=1,n1m  
        ip=ipv(ic)
        vxh(1,ic,jc) = (q1(ic,jc,kc)+q1(ip,jc,kc))*0.5
        vxh(2,ic,jc) = (q2(ic,jc,kc)+q2(ic,jp,kc))*0.5/rm(jc)
        vxh(3,ic,jc) = (q3(ic,jc,kc)+q3(ic,jc,kp))*0.5
       end do
      end do

ccccc Points close to the inner and outer cylinder      
      do ic=1,n1m
       vxh(1,ic,1)   = 0.
       vxh(1,ic,n2)  = 0.
       vxh(2,ic,1)   = 0.
       vxh(2,ic,n2)  = 0.
       vxh(3,ic,1)   = 0.
       vxh(3,ic,n2)  = 0.
      enddo

cccc  Copy data to assure periodic plotting in azimutal direction
      do jc=1,n2
       vxh(1,n1,jc)  = vxh(1,1,jc)
       vxh(2,n1,jc)  = vxh(2,1,jc)
       vxh(3,n1,jc)  = vxh(3,1,jc)
      enddo

      n2pp=1
      n1pp=1
      namfi3='fh'//ipfi//'.dat'
      
      open(59,file=namfi3,status='unknown')
      rewind(59)
      write(59,*) (n1-1)/n1pp+1,(n2-1)/n2pp+1
      write(59,*) epsil,lamb,re,time 
      write(59,*) ((vxh(1,i,j),i=1,n1,n1pp),j=1,n2,n2pp)
      write(59,*) ((vxh(2,i,j),i=1,n1,n1pp),j=1,n2,n2pp)
      write(59,*) ((vxh(3,i,j),i=1,n1,n1pp),j=1,n2,n2pp)
      close(59)

#ifdef MPI
      end if
#endif

!RO    Write header file for visit

#ifdef MPI
       if (myid.eq.masterid) then
#endif

         namfi4='fh'//ipfi//'header.bov'
         open(59,file=namfi4,status='unknown',form='formatted')
         rewind(59)

         write(59,130) ipfi
         write(59,131) namfi3
         write(59,132) n1m,n2
         write(59,*) "DATA_FORMAT: DOUBLE"
         write(59,*) "VARIABLE: q_primitive"
         write(59,*) "DATA_ENDIAN: BIG"
         write(59,134) 0.,rint
         write(59,135) 6.283, rext-rint
         close(59)

#ifdef MPI
       end if
#endif

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c    midradius cylinder cut
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      
      jc=n2m/2+1                                                     
      jp=jc+1
      
ccccc Interior domain      
#ifdef MPI
      do kc=lowb_k(myid),upb_k(myid)
#else
      do kc=1,n3m                                                     
#endif
       kp=kpv(kc) 
       do ic=1,n1m                                                     
        ip=ipv(ic)
        vxr(1,ic,kc) = (q1(ic,jc,kc)+q1(ip,jc,kc))*0.5
        vxr(2,ic,kc) = (q2(ic,jc,kc)+q2(ic,jp,kc))*0.5/rm(jc)
        vxr(3,ic,kc) = (q3(ic,jc,kc)+q3(ic,jc,kp))*0.5
       end do
      end do

cccc  Copy data to assure periodic plotting in azimutal direction

!RO   Once again, only necessary if MPI is not split in k direction

#ifdef MPI
      do kc=lowb_k(myid),upb_k(myid)
#else
      do kc=1,n3m
#endif
       vxr(1,n1,kc)  = vxr(1,1,kc)
       vxr(2,n1,kc)  = vxr(2,1,kc)
       vxr(3,n1,kc)  = vxr(3,1,kc)
      enddo

#ifndef MPI
      do ic=1,n1m
       vxr(1,ic,n3)  = vxr(1,ic,1)
       vxr(2,ic,n3)  = vxr(2,ic,1)
       vxr(3,ic,n3)  = vxr(3,ic,1)
      enddo
#endif


      n3pp=1
      n1pp=1
      
#ifdef MPI
!RO   Something similar to above is done. Data is not written in a sequential
!RO   manner, must check if this is right

!RO   Write movie header data

      namfi3='fr'//ipfi//'MPIheader.dat'

      if (masterid == myid) then
       open(59,file=namfi3,status='unknown')
       rewind(59)
       write(59,*) n1,n3
       write(59,*) epsil,lamb,re,time 
       close(59)
      end if

!RO   Write movie data

      namfi3='fr'//ipfi//'.dat'

      mpi_amount=m1*(upb_k(myid)-lowb_k(myid)+1)*3

      lb=0
      call MPI_TYPE_GET_EXTENT(MPI_DOUBLE_PRECISION, lb, extent, ierr)

      partial_offset=(lowb_k(myid)-1)*m1*extent*3

       call MPI_FILE_WRITE(mpi_fh, 
     %   vxr(1:3,1:m2,lowb_k(myid):upb_k(myid)), mpi_amount,
     %   MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)

       call MPI_FILE_CLOSE(mpi_fh,ierr)
 
#else
      namfi3='fr'//ipfi//'.dat'
      open(59,file=namfi3,status='unknown')
      rewind 59
      write(59,*) (n1-1)/n1pp+1,(n3-1)/n3pp+1
      write(59,*) epsil,lamb,re,time 
      write(59,*) ((vxr1(i,k),i=1,n1,n1pp),k=1,n3,n3pp)
      write(59,*) ((vxr2(i,k),i=1,n1,n1pp),k=1,n3,n3pp)
      write(59,*) ((vxr3(i,k),i=1,n1,n1pp),k=1,n3,n3pp)                 
      close(59)
#endif

!RO    Write header file for visit

#ifdef MPI
       if (myid.eq.masterid) then
#endif

         namfi4='fr'//ipfi//'header.bov'
         open(59,file=namfi4,status='unknown',form='formatted')
         rewind(59)

         write(59,130) ipfi
         write(59,131) namfi3
         write(59,132) m1,m3m
         write(59,*) "DATA_FORMAT: DOUBLE"
         write(59,*) "VARIABLE: q_primitive"
         write(59,*) "DATA_ENDIAN: BIG"
         write(59,134) 0.,0.
         write(59,135) 6.283, alx3d

         close(59)

#ifdef MPI
       end if
#endif
       
      return                                                            
      end                                                               

c************************************************************************
c                                                                       *
c     ********* subrout pricor ******************                       *
c                                                                       *
c************************************************************************
      subroutine pricmov
#ifdef MPI
      USE mpi_routines
      USE mympi_variables
#endif

#ifdef F90
      USE params
      IMPLICIT none
      integer ic,jc,kc,ip,jm,jp
      integer i,j,k
#else
      include 'param.f'
#endif

      integer n1pp, n2pp, n3pp
      real rcdop(2*m2),zzdop(m3),thdop(m1)
      real xx(m1,m2),yy(m1,m2)
      character*70 namfile

#ifdef MPI
!RO   Only master process outputs
      if (masterid==myid) then      
#endif

      do k=1,n3
      zzdop(k) = zz(k)
      end do
      
      do j=1,n2
      rcdop(j)    = rc(j)
      end do
      
      namfile='cover.dat'

      n3pp=(n3-1)/n3p+1                                                 
      n2pp=(n2-1)/n2p+1                                                 
      n1pp=(n1-1)/n1p+1                                                 
      
      open(18,file=namfile,status='unknown')
      write(18,*) n2,n3
      write(18,*) 
     1            ((rcdop(j),j=1,n2),k=1,n3),
     1            ((zzdop(k),j=1,n3),k=1,n3)  
      close(18)
      
      
      do j=1,n2
        do i=1,n1
          xx(i,j) = rc(j)*cos(thetac(i))
          yy(i,j) = rc(j)*sin(thetac(i))
        end do
      end do
      
      open(18,file='cohor.dat',status='unknown')
      n1pp=1
      n2pp=1
      write(18,*) (n1-1)/n1pp+1,(n2-1)/n2pp+1
      write(18,*) 
     1            ((xx(i,j),i=1,n1,n1pp),j=1,n2,n2pp),
     1            ((yy(i,j),i=1,n1,n1pp),j=1,n2,n2pp)  
      close(18)



      open(18,file='corad.dat',status='unknown')
      write(18,*) n1,n3
      write(18,*) 
     1            ((thetac(i),i=1,n1),k=1,n3),
     1            ((zzdop(k),i=1,n1),k=1,n3)  
      close(18)      

#ifdef MPI
      end if
#endif

      return                                                            
      end                                                               
