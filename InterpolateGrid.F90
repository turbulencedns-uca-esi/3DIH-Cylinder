!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: InterpolateGrid.F90                            !
!    CONTAINS: subroutines InterpolateGrid, Bracket       !
!                                                         !
!    PURPOSE: Read one field from a restart file on       !
!     another grid and interpolate it (trilinear) to the  !
!     grid of this run. Each process reads the planes     !
!     that it needs                                       !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     ivar: 1 = qt, 2 = qr, 3 = qz, 4 = temperature
!     ihead, head: header of the restart files, see ReadFlowField
!
!     The old points are completed with the boundaries: at the walls the
!     velocity is zero (or equal to the last value, if free-slip) and the
!     temperature is the wall one (side wall: adiabatic). At the axis the
!     neighbour of the first centre is the cell on the opposite side,
!     where the azimuthal direction, and so the sign of qt, is reversed.

      subroutine InterpolateGrid(ivar,filnam,dsetname,ihead,head,qnew)
      use param
      use mpi_param, only: kstart,kend
      implicit none
      integer, intent(in) :: ivar,ihead(5)
      character(*), intent(in) :: filnam,dsetname
      real(dp), intent(in) :: head(5)
      real(dp), intent(inout) :: qnew(n1,n2,kstart-1:kend+1)
      integer :: ntho,nro,nzo,n1o,n2o,n3o,nrn
      integer :: i,j,k,io,ip,k1,k2,npl,l
      integer :: i0(nth),i1(nth),j0(n2),k0(kstart:kend)
      real(dp) :: wt(nth),wr(n2),wz(kstart:kend),x,s,ab(0:1),wall
      real(dp), allocatable :: old(:,:,:),qold(:,:,:)
      real(dp), allocatable :: rco(:),zzo(:),ro_(:),zo(:)

      n1o=ihead(1); n2o=ihead(2); n3o=ihead(3)
      ntho=n1o-1; nro=n2o-1; nzo=n3o-1
!
!     old points 0..n in r and z, boundaries included
!
      allocate(rco(n2o),zzo(n3o),ro_(0:n2o),zo(0:n3o))
      call RadialGrid(n2o,r0,ihead(4),head(3),rco)
      call AxialGrid(n3o,alx3,ihead(5),head(4),zzo)
      if(ivar.eq.2) then
        ro_(0)=-rco(2)
        ro_(1:n2o)=rco
      else
        ro_(1:nro)=0.5d0*(rco(1:nro)+rco(2:n2o))
        ro_(0)=-ro_(1)
        ro_(n2o)=r0
      endif
      if(ivar.eq.3) then
        zo(0)=-zzo(2)
        zo(1:n3o)=zzo
      else
        zo(0)=0.d0
        zo(1:nzo)=0.5d0*(zzo(1:nzo)+zzo(2:n3o))
        zo(n3o)=alx3
      endif
!
!     position of the new points among the old ones
!
      s=0.5d0
      if(ivar.eq.1) s=0.d0
      do i=1,nth
        x=(real(i-1,dp)+s)*real(ntho,dp)/real(nth,dp)-s
        io=floor(x)
        wt(i)=x-real(io,dp)
        i0(i)=modulo(io,ntho)+1
        i1(i)=modulo(io+1,ntho)+1
      enddo
      nrn=nr
      if(ivar.eq.2) nrn=n2
      do j=1,nrn
        x=rm(min(j,nr))
        if(ivar.eq.2) x=rc(j)
        call Bracket(n2o,ro_,x,j0(j),wr(j))
      enddo
      do k=kstart,kend
        x=zm(k)
        if(ivar.eq.3) x=zz(k)
        call Bracket(n3o,zo,x,k0(k),wz(k))
      enddo
!
!     read the planes k1..k2, and add the boundaries in r and z. The file
!     has the planes 1..nzo.
!
      k1=max(minval(k0),1)
      k2=max(min(maxval(k0)+1,nzo),k1)
      npl=k2-k1+1
      allocate(old(n1o,n2o,k1:k2),qold(ntho,0:n2o,k1-1:k2+1))
      call HdfSlab(.false.,.false.,filnam,dsetname,3,(/n1o,n2o,nzo/), &
                   (/n1o,n2o,npl/),(/0,0,k1-1/),n1o*n2o*npl,old)
      do k=k1,k2
        qold(:,1:n2o,k)=old(1:ntho,1:n2o,k)
!       axis; for qr, which is zero there, row 0 is not used
        do i=1,ntho
          ip=modulo(i-1+ntho/2,ntho)+1
          qold(i,0,k)=old(ip,1,k)
          if(ivar.eq.1) qold(i,0,k)=-old(ip,1,k)
        enddo
!       side wall
        if(ivar.eq.2) then
          qold(:,1,k)=0.d0
          qold(:,n2o,k)=0.d0
        else
          qold(:,n2o,k)=qold(:,nro,k)
          if(ivar.ne.4.and.inslwr.eq.1) qold(:,n2o,k)=0.d0
        endif
      enddo
!     lower and upper wall
      qold(:,:,k1-1)=qold(:,:,k1)
      qold(:,:,k2+1)=qold(:,:,k2)
      if(k1.eq.1.and.(ivar.ge.3.or.inslws.eq.1)) qold(:,:,0)=0.d0
      if(k2.eq.nzo.and.(ivar.ge.3.or.inslwn.eq.1)) qold(:,:,n3o)=0.d0
!
!     interpolate
!
      do k=kstart,kend
        do j=1,nrn
          do i=1,nth
            do l=0,1
              ab(l)=(1.d0-wr(j))*((1.d0-wt(i))*qold(i0(i),j0(j),k0(k)+l) &
                                 +wt(i)*qold(i1(i),j0(j),k0(k)+l)) &
                   +wr(j)*((1.d0-wt(i))*qold(i0(i),j0(j)+1,k0(k)+l) &
                          +wt(i)*qold(i1(i),j0(j)+1,k0(k)+l))
            enddo
!           wall temperature
            if(ivar.eq.4) then
              wall=denbs(i,j)
              if(k0(k).eq.0) ab(0)=wall
              wall=denbn(i,j)
              if(k0(k)+1.eq.n3o) ab(1)=wall
            endif
            qnew(i,j,k)=(1.d0-wz(k))*ab(0)+wz(k)*ab(1)
          enddo
        enddo
      enddo

      return
      end subroutine InterpolateGrid

!==============================================================================
!     Interval i0 with x(i0) <= x0 <= x(i0+1), and the weight of x(i0+1)

      subroutine Bracket(n,x,x0,i0,w)
      use precision_mod, only: dp
      implicit none
      integer, intent(in) :: n
      real(dp), intent(in) :: x(0:n),x0
      integer, intent(out) :: i0
      real(dp), intent(out) :: w

      i0=0
      do while(i0.lt.n-1)
        if(x(i0+1).gt.x0) exit
        i0=i0+1
      enddo
      w=(x0-x(i0))/(x(i0+1)-x(i0))
      w=min(max(w,0.d0),1.d0)

      return
      end subroutine Bracket
