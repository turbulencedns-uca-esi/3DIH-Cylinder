!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SlabDump.F90                                   !
!    CONTAINS: subroutines InitSlabDump, SlabDump,        !
!     WriteHorizSlab                                      !
!                                                         !
!    PURPOSE: Time series at probes and rings, and 2D     !
!     slices of the fields, written to stst2/ every       !
!     tframe (slices = 1)                                 !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     Files, with NNNNNNNN = nint(time/tframe):
!       stst2/densaxcutN.h5    temperature on the (r,z) half planes at the
!                              last (dens_1) and the opposite (dens_2) cell
!       stst2/slab1q1_, q2_, q3_, dens_   mid-height; q2 is r*v_r at the
!                              r face, q3 is averaged to the centre
!       stst2/slab3dens_, slab5dens_      first and last cell at the walls
!       probeline1.out, probeline2.out    time, T and v_z at three radii,
!                              theta cell 1, heights z_probe(1:2)
!       ring1.out, ring2.out   time, then 20 azimuthal points of T,
!                              v_theta, r*v_r and v_z at radius r_probe(3),
!                              heights height - z_slab and z_slab
!     The indices used are written to stst2locs.out.

      subroutine InitSlabDump
      use param
      use mpih
      use mpi_param
      use stat2_param
      implicit none
      integer :: i,u
      character(len=6) :: pos

      kprobe1=FirstAbove(nz,zm,probez1)
      kprobe2=FirstAbove(nz,zm,probez2)
      kslab1=FirstAbove(nz,zm,alx3*0.5d0)
      kslab2=FirstAbove(nz,zm,alx3-slabdumpz)
      kslab3=1
      kslab4=FirstAbove(nz,zm,slabdumpz)
      kslab5=nz
      jprobe1=FirstAbove(nr,rm,prober1)
      jprobe2=FirstAbove(nr,rm,prober2)
      jprobe3=FirstAbove(nr,rm,prober3)

      idprobe1=Owner(kprobe1)
      idprobe2=Owner(kprobe2)
      idslab1=Owner(kslab1)
      idslab2=Owner(kslab2)
      idslab3=Owner(kslab3)
      idslab4=Owner(kslab4)
      idslab5=Owner(kslab5)

      pos='append'
      if(ireset.eq.1) pos='rewind'
      if(myid.eq.idprobe1) open(44,file='probeline1.out',position=pos)
      if(myid.eq.idprobe2) open(45,file='probeline2.out',position=pos)
      if(myid.eq.idslab2) open(46,file='ring1.out',position=pos)
      if(myid.eq.idslab4) open(47,file='ring2.out',position=pos)

      if(myid.eq.0) then
        open(newunit=u,file='stst2locs.out',status='unknown')
        write(u,*) kprobe1,kprobe2
        write(u,*) kslab1,kslab2,kslab3,kslab4,kslab5
        write(u,*) jprobe1,jprobe2,jprobe3
        write(u,*) nr/2
        write(u,*) (max(1,nint(i*0.05d0*nth)),i=1,20)
        close(u)
      endif

      return

      contains

!     first centre above x0, or the last one
      integer function FirstAbove(n,x,x0)
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n),x0
      do FirstAbove=1,n-1
        if(x(FirstAbove).gt.x0) return
      enddo
      end function FirstAbove

!     process that holds plane k
      integer function Owner(k)
      integer, intent(in) :: k
      do Owner=0,numtasks-2
        if(k.le.offsetk(Owner)+countk(Owner)) return
      enddo
      end function Owner

      end subroutine InitSlabDump

!==============================================================================

      subroutine SlabDump
      use param
      use local_arrays, only: temp,qt,qr,qz
      use mpih
      use mpi_param
      use stat2_param
      implicit none
      integer :: i,nk,iring(20)
      character(len=8) :: ipfi
      character(len=40) :: fnam

      write(ipfi,'(i8.8)') nint(time/tframe)
!
!     axial cut of the temperature, all processes
!
      nk=kend-kstart+1
      fnam='stst2/densaxcut'//ipfi//'.h5'
      call HdfSlab(.true.,.true.,fnam,'dens_1',2,(/nr,nz/),(/nr,nk/), &
                   (/0,kstart-1/),nr*nk,temp(nth,1:nr,kstart:kend))
      call HdfSlab(.true.,.false.,fnam,'dens_2',2,(/nr,nz/),(/nr,nk/), &
                   (/0,kstart-1/),nr*nk,temp(nth/2,1:nr,kstart:kend))
!
!     horizontal slices
!
      if(myid.eq.idslab1) then
        call WriteHorizSlab('slab1q1_',qt(1:nth,1:nr,kslab1))
        call WriteHorizSlab('slab1q2_',qr(1:nth,1:nr,kslab1))
        call WriteHorizSlab('slab1q3_',0.5d0*(qz(1:nth,1:nr,kslab1) &
                                       +qz(1:nth,1:nr,kslab1+1)))
        call WriteHorizSlab('slab1dens_',temp(1:nth,1:nr,kslab1))
      endif
      if(myid.eq.idslab3) &
        call WriteHorizSlab('slab3dens_',temp(1:nth,1:nr,kslab3))
      if(myid.eq.idslab5) &
        call WriteHorizSlab('slab5dens_',temp(1:nth,1:nr,kslab5))
!
!     rings and probes
!
      do i=1,20
        iring(i)=max(1,nint(i*0.05d0*nth))
      enddo
      if(myid.eq.idslab2) write(46,321) time, &
        temp(iring,jprobe3,kslab2),qt(iring,jprobe3,kslab2), &
        qr(iring,jprobe3,kslab2),qz(iring,jprobe3,kslab2)
      if(myid.eq.idslab4) write(47,321) time, &
        temp(iring,jprobe3,kslab4),qt(iring,jprobe3,kslab4), &
        qr(iring,jprobe3,kslab4),qz(iring,jprobe3,kslab4)
      if(myid.eq.idprobe1) write(44,321) time, &
        temp(1,(/jprobe1,jprobe2,jprobe3/),kprobe1), &
        qz(1,(/jprobe1,jprobe2,jprobe3/),kprobe1)
      if(myid.eq.idprobe2) write(45,321) time, &
        temp(1,(/jprobe1,jprobe2,jprobe3/),kprobe2), &
        qz(1,(/jprobe1,jprobe2,jprobe3/),kprobe2)
  321 format(81(2x,e13.5))

      return

      contains

!     one (theta,r) plane, with the time (serial)
      subroutine WriteHorizSlab(name,var)
      character(*), intent(in) :: name
      real(dp), intent(in) :: var(nth,nr)
      character(len=40) :: fslab
      fslab='stst2/'//name//ipfi//'.h5'
      call HdfCreateFile(fslab)
      call HdfWriteReal1D(fslab,'var',nth,nr,var)
      call HdfWriteScalar(fslab,'time',time)
      end subroutine WriteHorizSlab

      end subroutine SlabDump
