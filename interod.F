      program zinterp
      USE mpi
      IMPLICIT NONE

      integer m1in, m2in, m3in
      integer m1out, m2out, m3out

      parameter(m1in=641,m2in=321,m3in=321)
      parameter(m1out=801,m2out=401,m3out=401)

      integer ierr, mpi_fh, ierr2
      integer amoder, amodew, info
      integer mpi_amount

      character*70 filcnw
      character*70 filcnw2

      real q1max, q2max, q3max
      real aaa, time, pi, strr
      real dx1, dx2, dx3, dx1q, dx2q, dx3q
      real dx1in, dx2in, dx3in, dx1qin, dx2qin, dx3qin
      real tstr, etdp, strb, rmed, rint
      real str3, rext, r0, x2dp, rcdp, x3
      real dkp, dkm, iim, ii, dip, dim, alx3, djm, djp

      real,dimension(:,:,:),allocatable :: q1in, q2in, q3in
      real,dimension(:,:,:),allocatable :: q1out, q2out, q3out

      real,dimension(m1in) :: thetac, thetam
      real,dimension(m2in) :: g2rc, rc, rm, g2rm
      real,dimension(m3in) :: etaz, g3m, zz, zm, g3rm, g3rc

      real,dimension(m1out) :: thetacin, thetamin
      real,dimension(m2out) :: g2rcin, rcin, rmin, g2rmin
      real,dimension(m3out) :: etazin, g3min, zzin, zmin, g3rmin, g3rcin

      integer n1in, n2in, n3in, n1min, n2min, n3min
      integer n1out, n2out, n3out, n1mout, n2mout, n3mout
      integer n1outm2, n3outm2
      integer n1, n2, n3, n1m, n2m, n3m
      integer n1inm2, n2inm2, n3inm2
      integer i,j,k, ic, ip, kc, kp, jc, jp
      integer istr, kkm, kk, jjm, jj,  n2outm2

      integer,dimension(m1in) :: imv, ipv, isym
      integer,dimension(m2in) :: jmv, jpv, kmc, jpc, jmc
      integer,dimension(m2in) :: jup, jum
      integer,dimension(m3in) :: kmv, kpv, kpc, kup, kum

      call MPI_INIT(ierr)

      pi=2.d0*asin(1.d0)                

c
c     parameters for this grid
c

      alx3 = 2*pi*0.4
      strb = 2.0
      strr = 1.80
      etdp = 0.65
      rmed = 1.80
      rext = 1.4

      r0   = rext
      rint = 0.

      amoder=MPI_MODE_RDONLY
      amodew=ior(MPI_MODE_WRONLY,MPI_MODE_CREATE)
      info=MPI_INFO_NULL
      write(*,*) m1out*m2out*m3out

      filcnw2 = 'continuaMPIgrid.dat'
      
      open(13,file=filcnw2,status='unknown')
      rewind(13)                                                      
      read(13,*) n1in,n2in,n3in
      read(13,*) aaa,aaa,aaa,time
      close(13)

      n1min = n1in - 1
      n2min = n2in - 1
      n3min = n3in - 1

      allocate(q1in(n1in,n2in,n3min))
      allocate(q2in(n1in,n2in,n3min))
      allocate(q3in(n1in,n2in,n3min))

      mpi_amount=n1in*n2in*n3min

      filcnw2 = 'continuaMPI_q1.dat'

      call MPI_FILE_OPEN(MPI_COMM_WORLD,filcnw2,amoder, 
     %  MPI_INFO_NULL,mpi_fh,ierr)

      call MPI_FILE_READ(mpi_fh, 
     %  q1in, mpi_amount, MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)

      call MPI_FILE_CLOSE(mpi_fh,ierr)

      filcnw2 = 'continuaMPI_q2.dat'

      call MPI_FILE_OPEN(MPI_COMM_WORLD,filcnw2,amoder, 
     %  MPI_INFO_NULL,mpi_fh,ierr)

      call MPI_FILE_READ(mpi_fh, 
     %  q2in, mpi_amount, MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)

      call MPI_FILE_CLOSE(mpi_fh,ierr)

      filcnw2 = 'continuaMPI_q3.dat'

      call MPI_FILE_OPEN(MPI_COMM_WORLD,filcnw2,amoder, 
     %  MPI_INFO_NULL,mpi_fh,ierr)

      call MPI_FILE_READ(mpi_fh, 
     %  q3in, mpi_amount, MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)

      call MPI_FILE_CLOSE(mpi_fh,ierr)

      n1inm2 = +1
      n2inm2 = m2in/2+1
      n3inm2 = m3in/2+1

C**********************************************************
      q1max = -10
      q2max = -10
      q3max = -10

      do k=1,n3min
       do j=1,n2in
          do i=1,n1in
             q1max = max(q1max,abs(q1in(i,j,k)))
             q2max = max(q2max,abs(q2in(i,j,k)))
             q3max = max(q3max,abs(q3in(i,j,k)))
          end do
       end do
      end do

      write(6,*) ' ------ Maxima input values: ----------- '
      write(6,*) ' Q_1 = ',q1max,' Q_2 = ',q2max,' Q_3 = ',q3max

c
c***********************************************************************
c
      write(6,*) ' ------ Original data in a sample point ------------'
      write(6,*) ' Q1_s = ',q1in(n1inm2,n2inm2,n3inm2)
      write(6,*) ' Q2_s = ',q2in(n1inm2,n2inm2,n3inm2)
      write(6,*) ' Q3_s = ',q3in(n1inm2,n2inm2,n3inm2)
      write(6,*) ' Original grid Nth = ',n1in,
     %           ' Nr = ',n2in,' Nz = ',n3in

      n1out = m1out
      n2out = m2out
      n3out = m3out

      n1mout = n1out - 1
      n2mout = n2out - 1
      n3mout = n3out - 1

      write(6,*) ' Number of points in the azimuthal direction ', n1out
      write(6,*) ' Number of points in the radial direction ', n2out
      write(6,*) ' Number of points in the vertical direction ', n3out

      allocate(q1out(n1out,n2out,n3out))
      allocate(q2out(n1out,n2out,n3out))
      allocate(q3out(n1out,n2out,n3out))


C     switch to roberto notation to avoid introducing errors in the program
c     for this in suffix means variables after interpolation, no suffix
c     means variables before interpolation

      n1=n1in
      n2=n2in
      n3=n3in

      n1m=n1min
      n2m=n2min
      n3m=n3min

      n1in=n1out
      n2in=n2out
      n3in=n3out

      n1min=n1mout
      n2min=n2mout
      n3min=n3mout

c
c     inline of subroutine meshes
c

      dx1=2.*pi/float(n1m)                                              
      dx2=1.d0/float(n2m)  
      dx3=1.d0/float(n3m) 
      dx1=1.d0/dx1       
      dx2=1.d0/dx2            
      dx3=1.d0/dx3             
      dx1q=dx1*dx1                             
      dx2q=dx2*dx2                             
      dx3q=dx3*dx3                             

c
c     inline of subroutine indic
c

      do 1 ic=1,n1m
        ip=ic+1
        imv(ic)=ic-1
        if(ic.eq.1) imv(ic)=n1m
        ipv(ic)=ic+1
        if(ic.eq.n1m) ipv(ic)=1
    1 continue
c
c    symmetrical index for the azimuthal location
c    i + pi
c
      do i=1,n1m
       isym(i) = i + n1m/2
       if(isym(i).gt.n1m) isym(i) = isym(i) - n1m
      enddo
c
c   streamwise direction
c
      do 4 kc=1,n3m
        kmv(kc)=kc-1
        kpv(kc)=kc+1
        if(kc.eq.1) kmv(kc)=n3m
        if(kc.eq.n3m) kpv(kc)=1
    4 continue
c
c     direction normal to non-slip walls
c
      do 150 kc=1,n3m
        kpc(kc)=kpv(kc)-kc
        kmc(kc)=kc-kmv(kc)
        kup(kc)=1-kpc(kc)
        kum(kc)=1-kmc(kc)
  150 continue
c
c   indices for radial direction
c
      do 3 jc=1,n2m
        jmv(jc)=jc-1
        jpv(jc)=jc+1
        if(jc.eq.1) jmv(jc)=jc
        if(jc.eq.n2m) jpv(jc)=jc
    3 continue
c
c   indices for radial direction
c
      do 15 jc=1,n2m
        jpc(jc)=jpv(jc)-jc
        jmc(jc)=jc-jmv(jc)
        jup(jc)=1-jpc(jc)
        jum(jc)=1-jmc(jc)
   15 continue

c
c     inline of subroutine meshesin
c

      dx1in=2.*pi/float(n1min)                                   
      dx2in=1.d0/float(n2min)                                         
      dx3in=1.d0/float(n3min)                                      
      dx1in=1.d0/dx1in
      dx2in=1.d0/dx2in
      dx3in=1.d0/dx3in
      dx1qin=dx1in*dx1in
      dx2qin=dx2in*dx2in
      dx3qin=dx3in*dx3in

c
c     AZIMUTHAL COORDINATE DEFINITION
c
      do i=1,n1                                                      
        thetac(i)= float(i-1)/dx1                               
      end do
      do i=1,n1m                                                     
        thetam(i)= (float(i-1)+0.5d0)/dx1 
      end do
      thetam(n1) = thetam(n1m)+1./dx1
c
c     RADIAL COORDINATE DEFINITION
c
      tstr= tanh(strr)
      rint = 1.d0
      rext = r0
c

c      CLUSTERING AT THE EXTERNAL RADIAL WALL
c                       and
c             CLUSTERING AT THE AXIS
c

        rc(1)=rint
        do j=2,n2
         x2dp=float(2*j-n2-1)/float(n2m)
         rcdp=(1+tanh(strr*x2dp)/tstr)*0.5
         rc(j)=rint+rcdp*(rext-rint)
           if(rc(j).lt.0.or.rc(j).gt.rext)then
            write(*,*)'Forza la griglia: ','rc(',j,')=',rc(j)
            stop
            endif
         end do
c
c     STAGGERED COORDINATES AND
c     METRIC QUANTITIES
c
      do j=1,n2m
        rm(j)=(rc(j)+rc(j+1))*0.5d0
        g2rm(j)=(rc(j+1)-rc(j))*dx2
      end do
      do j=2,n2m
        g2rc(j)=(rc(j+1)-rc(j-1))*dx2*0.5d0
      end do
      g2rc(1)=(rc(2)-rc(1))*dx2
      g2rc(n2)=(rc(n2)-rc(n2m))*dx2
c
c     AXIAL COORDINATE DEFINITION
c     UNIFORM GRID
c
      do k=1,n3
        x3=float(k-1)/float(n3m)
        etaz(k)=alx3*x3
        zz(k)=etaz(k)
      enddo

      do k=1,n3m
        zm(k)=(zz(k)+zz(k+1))*0.5d0
        g3rm(k)=(zz(k+1)-zz(k))*dx3
      enddo
      do k=2,n3m
        g3rc(k)=(zz(k+1)-zz(k-1))*dx3*0.5d0
      enddo
      g3rc(1)=(zz(2)-zz(1))*dx3
      g3rc(n3)= (zz(n3)-zz(n3m))*dx3

c
c     AZIMUTHAL COORDINATE DEFINITION
c
      do i=1,n1in
        thetacin(i)= float(i-1)/dx1in     
      end do
      do i=1,n1min                                                   
        thetamin(i)= (float(i-1)+0.5d0)/dx1in
      end do
c
c     RADIAL COORDINATE DEFINITION
c
      tstr= tanh(strr)
      rint = 1.0d0
      rext = r0

c
c      CLUSTERING AT THE EXTERNAL RADIAL WALL
c                       and
c             CLUSTERING AT THE AXIS
c

        rcin(1)=rint
        do j=2,n2in
        x2dp=float(2*j-n2in-1)/float(n2min)
        rcdp=(1+tanh(strr*x2dp)/tstr)*0.5
        rcin(j)=rint+rcdp*(rext-rint)
         if(rcin(j).lt.0.or.rcin(j).gt.rext)then
          write(*,*)'Forza la griglia: ','rc(',j,')=',rc(j)
          stop
         endif
        end do
c
c     STAGGERED COORDINATES AND
c     METRIC QUANTITIES
c
      do j=1,n2min
        rmin(j)=(rcin(j)+rcin(j+1))*0.5d0
        g2rmin(j)=(rcin(j+1)-rcin(j))*dx2in
      end do
      do j=2,n2min
        g2rcin(j)=(rcin(j+1)-rcin(j-1))*dx2in*0.5d0
      end do
      g2rcin(1)=(rcin(2)-rcin(1))*dx2in
      g2rcin(n2)=(rcin(n2)-rcin(n2m))*dx2in

c
c     AXIAL COORDINATE DEFINITION
c     UNIFORM GRID
c
        do k=1,n3in
          x3=float(k-1)/float(n3min)
          etazin(k)=alx3*x3
          zzin(k)=etazin(k)
        enddo
c
c     STAGGERED COORDINATES AND
c     METRIC QUANTITIES
c
      do k=1,n3min
        zmin(k)=(zzin(k)+zzin(k+1))*0.5d0
        g3rmin(k)=(zzin(k+1)-zzin(k))*dx3in
      enddo
      do k=2,n3min
        g3rcin(k)=(zzin(k+1)-zzin(k-1))*dx3in*0.5d0
      enddo
      g3rcin(1)=(zzin(2)-zzin(1))*dx3in
      g3rcin(n3in)= (zzin(n3in)-zzin(n3min))*dx3in
c
c     WRITE GRID INFORMATION
c
       open(unit=98,file='radcorin.out',status='unknown')
      do j=1,n2in
        write(98,345) j,rcin(j),rmin(j),g2rcin(j),g2rmin(j)
      end do
      close(98)
      open(unit=78,file='axicorin.out',status='unknown')
      do k=1,n3in
        write(78,345) k,zzin(k),zmin(k),g3rcin(k),g3rmin(k)
      end do
      close(78)
 345  format(i4,4(2x,e13.5))
      open(unit=78,file='thecorin.out',status='unknown')
      do i=1,n1in
        write(78,345) i,thetacin(i),thetamin(i)
      end do

c
c     the interpolation starts
c
c   ------- Q1 vel. component ------------
c
      write(6,*) ' interpolating az. vel.   ...... '
      kkm = 1
      do kk = 2,n3min-1
       do k = kkm,n3m
       kp = kpv(k)
       if((zm(k).le.zmin(kk)).and.(zm(kp).gt.zmin(kk))) then
        kkm = k
        go to 1300
       end if
       end do
       dkp = zm(kp)-zm(k)
       dkm = 0.
       go to 1301
 1300  dkp = zm(kp)-zmin(kk)
       dkm = zmin(kk)-zm(k)
 1301  jjm = 1
       do jj = 2,n2min-1
        do j = jjm,n2m
         jp = jpv(j)
         if((rm(j).le.rmin(jj)).and.(rm(jp).gt.rmin(jj))) then
          jjm = j
          go to 2300
         end if
        end do
        djp = rm(jp)-rm(j)
        djm = 0.
        go to 2301
 2300   djp = rm(jp)-rmin(jj)
        djm = rmin(jj)-rm(j)
 2301   iim = 1
        do ii = 2,n1min-1
         do i = iim,n1m
          ip = i+1
          if((thetac(i).le.thetacin(ii)).and.
     %       (thetac(ip).gt.thetacin(ii))) then
           iim = i
           go to 3300
          end if
         end do
         dip = thetac(ip)-thetac(i)
         dim = 0.
         go to 3301
 3300    dip = thetac(ip)-thetacin(ii)
         dim = thetacin(ii)-thetac(i)
 3301    q1out(ii,jj,kk) =  (q1in(i,j,k)*dip*djp*dkp+
     %                       q1in(ip,j,k)*dim*djp*dkp+
     %                       q1in(i,jp,k)*dip*djm*dkp+
     %                       q1in(i,j,kp)*dip*djp*dkm+
     %                       q1in(i,jp,kp)*dip*djm*dkm+
     %                       q1in(ip,jp,k)*dim*djm*dkp+
     %                       q1in(ip,j,kp)*dim*djp*dkm+
     %                       q1in(ip,jp,kp)*dim*djm*dkm)/
     %                       ((dip+dim)*(djp+djm)*(dkp+dkm))
        end do
       end do
      end do
      do kk = 2,n3min
       do jj = 2,n2min
        q1out(1,jj,kk)=q1out(2,jj,kk)
        q1out(n1min,jj,kk)=q1out(n1min-1,jj,kk)
       end do
      end do
      do kk = 2,n3min
       do ii = 1,n1min
        q1out(ii,1,kk)=q1out(ii,2,kk)
        q1out(ii,n2min,kk)=q1out(ii,n2min-1,kk)
       end do
      end do
      do jj = 1,n2min
       do ii = 1,n1min
        q1out(ii,jj,1)=q1out(ii,jj,2)
        q1out(ii,jj,n3min)=q1out(ii,jj,1)
       end do
      end do
      write(6,*) ' done! '

c
c   ------- Q2 vel. component ------------
c
      write(6,*) ' interpolating rad. vel.   ...... '
      kkm = 1
      do kk = 2,n3min-1
       do k = kkm,n3m
        kp = kpv(k)
        if((zm(k).le.zmin(kk)).and.(zm(kp).gt.zmin(kk))) then
         kkm = k
         go to 1400
        end if
       end do
       dkp = zm(kp)-zm(k)
       dkm = 0.
       go to 1401
 1400  dkp = zm(kp)-zmin(kk)
       dkm = zmin(kk)-zm(k)
 1401  jjm = 1
       do jj = 2,n2min-1
        do j = jjm,n2m
         jp = j+1
         if((rc(j).le.rcin(jj)).and.(rc(jp).gt.rcin(jj))) then
          jjm = j
          go to 2400
         end if
        end do
        djp = rc(jp)-rc(j)
        djm = 0.
        go to 2401
 2400   djp = rc(jp)-rcin(jj)
        djm = rcin(jj)-rc(j)
 2401   iim = 1
        do ii = 2,n1min-1
         do i = iim,n1m
          ip = i+1
          if((thetam(i).le.thetamin(ii)).and.
     %       (thetam(ip).gt.thetamin(ii))) then
           iim = i
           go to 3400
          end if
         end do
         dip = thetam(ip)-thetam(i)
         dim = 0.
         go to 3401
 3400    dip = thetam(ip)-thetamin(ii)
         dim = thetamin(ii)-thetam(i)
 3401    q2out(ii,jj,kk) =  (q2in(i,j,k)*dip*djp*dkp+
     %                       q2in(ip,j,k)*dim*djp*dkp+
     %                       q2in(i,jp,k)*dip*djm*dkp+
     %                       q2in(i,j,kp)*dip*djp*dkm+
     %                       q2in(i,jp,kp)*dip*djm*dkm+
     %                       q2in(ip,jp,k)*dim*djm*dkp+
     %                       q2in(ip,j,kp)*dim*djp*dkm+
     %                       q2in(ip,jp,kp)*dim*djm*dkm)/
     %                       ((dip+dim)*(djp+djm)*(dkp+dkm))
        end do
       end do
      end do
      do kk = 2,n3min
       do jj = 2,n2min
        q2out(1,jj,kk)=q2out(2,jj,kk)
        q2out(n1min,jj,kk)=q2out(n1min-1,jj,kk)
       end do
      end do
      do kk = 2,n3min
       do ii = 1,n1min
        q2out(ii,1,kk)=0.
        q2out(ii,n2in,kk)=0.
       end do
      end do
      do jj = 1,n2min
       do ii = 1,n1min
        q2out(ii,jj,1)=q2out(ii,jj,2)
        q2out(ii,jj,n3min)=q2out(ii,jj,1)
       end do
      end do
      write(6,*) ' done! '

c
c   ------- Q3 vel. component ------------
      write(6,*) ' interpolating vert. vel.   ...... '
      kkm = 1
      do kk = 2,n3min-2
       do k = kkm,n3m-1
        kp = kpv(k)
        if((zz(k).le.zzin(kk)).and.(zz(kp).gt.zzin(kk))) then
         kkm = k
         go to 1500
        end if
       end do
       dkp = zz(kp)-zz(k)
       dkm = 0.
       go to 1501
 1500  dkp = zz(kp)-zzin(kk)
       dkm = zzin(kk)-zz(k)
 1501  jjm = 1
       do jj = 2,n2min-1
        do j = jjm,n2m
         jp = jpv(j)
         if((rm(j).le.rmin(jj)).and.(rm(jp).gt.rmin(jj))) then
          jjm = j
          go to 2500
         end if
        end do
        djp = rm(jp)-rm(j)
        djm = 0.
        go to 2501
 2500   djp = rm(jp)-rmin(jj)
        djm = rmin(jj)-rm(j)
 2501   iim = 1
        do ii = 2,n1min-1
         do i = iim,n1m
          ip = i+1
          if((thetam(i).le.thetamin(ii)).and.
     %       (thetam(ip).gt.thetamin(ii))) then
           iim = i
           go to 3500
          end if
         end do
         dip = thetam(ip)-thetam(i)
         dim = 0.
         go to 3501
 3500    dip = thetam(ip)-thetamin(ii)
         dim = thetamin(ii)-thetam(i)
 3501    if((dkm.lt.1e-7).and.(dkp.lt.1e-7))
     %    write(6,*) 'dkm',dkm,'dkp',dkp, k,kk
         q3out(ii,jj,kk) =  (q3in(i,j,k)*dip*djp*dkp+
     %                       q3in(ip,j,k)*dim*djp*dkp+
     %                       q3in(i,jp,k)*dip*djm*dkp+
     %                       q3in(i,j,kp)*dip*djp*dkm+
     %                       q3in(i,jp,kp)*dip*djm*dkm+
     %                       q3in(ip,jp,k)*dim*djm*dkp+
     %                       q3in(ip,j,kp)*dim*djp*dkm+
     %                       q3in(ip,jp,kp)*dim*djm*dkm)/
     %                       ((dip+dim)*(djp+djm)*(dkp+dkm))
        end do
       end do
      end do
      do kk = 2,n3mout
       do jj = 2,n2mout
        q3out(1,jj,kk)=q3out(2,jj,kk)
        q3out(n1mout,jj,kk)=q3out(n1mout-1,jj,kk)
       end do
      end do
      do kk = 2,n3mout
       do ii = 1,n1mout
        q3out(ii,1,kk)=q3out(ii,2,kk)
        q3out(ii,n2mout,kk)=q3out(ii,n2mout-1,kk)
       end do
      end do
      do jj = 2,n2mout
       do ii = 1,n1mout
        q3out(ii,jj,1)=q3out(ii,jj,2)
        q3out(ii,jj,n3mout)=q3out(ii,jj,n3mout-1)
       end do
      end do
      write(6,*) ' done! '

C     back to old notation now that the interpolation is over

      n1in=n1
      n2in=n2
      n3in=n3

      n1min=n1m
      n2min=n2m
      n3min=n3m

      n1outm2 = +1
      n2outm2 = n2mout/2+1
      n3outm2 = n3mout/2+1
      write(6,*) ' ------ Interpolated data in a sample point ------'
      write(6,*) ' Q1_sam = ',q1out(n1outm2,n2outm2,n3outm2)
      write(6,*) ' Q2_sam = ',q2out(n1outm2,n2outm2,n3outm2)
      write(6,*) ' Q3_sam = ',q3out(n1outm2,n2outm2,n3outm2)

      q1max = -10
      q2max = -10
      q3max = -10

      do k=1,n3out
         do j=1,n2out
            do i=1,n1out
               q1max = max(q1max,abs(q1out(i,j,k)))
               q2max = max(q2max,abs(q2out(i,j,k)))
               q3max = max(q3max,abs(q3out(i,j,k)))
            end do
         end do
      end do

      write(6,*) ' ------ Maxima output values: ----------- '
      write(6,*) ' Q_1 = ',q1max,' Q_2 = ',q2max,' Q_3 = ',q3max

C**********************************************************

      write(6,*) ' Writing output '

      mpi_amount=n1out*n2out*n3mout

      filcnw2 = 'continuaMPIgrid_out.dat'

      open(13,file=filcnw2,status='unknown')
      rewind(13)                                                      
      write(13,*) n1out,n2out,n3out
      write(13,*) aaa,aaa,aaa,time
      close(13)
 
      filcnw2 = 'continuaMPI_q1out.dat'

      call MPI_FILE_OPEN(MPI_COMM_WORLD,filcnw2,amodew, 
     %  MPI_INFO_NULL,mpi_fh,ierr)
      
      call MPI_FILE_WRITE(mpi_fh, 
     % q1out, mpi_amount, MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)

      call MPI_FILE_SET_ERRHANDLER(mpi_fh, ierr, ierr2)

      call MPI_FILE_CLOSE(mpi_fh,ierr)

      filcnw2 = 'continuaMPI_q2out.dat'

      call MPI_FILE_OPEN(MPI_COMM_WORLD,filcnw2,amodew, 
     %  MPI_INFO_NULL,mpi_fh,ierr)
      write(*,*) ierr

      call MPI_FILE_WRITE(mpi_fh, 
     % q2out, mpi_amount, MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
      write(*,*) ierr

      call MPI_FILE_SET_ERRHANDLER(mpi_fh, ierr, ierr2)

      call MPI_FILE_CLOSE(mpi_fh,ierr)
      write(*,*) ierr

      filcnw2 = 'continuaMPI_q3out.dat'

      call MPI_FILE_OPEN(MPI_COMM_WORLD,filcnw2,amodew, 
     %  MPI_INFO_NULL,mpi_fh,ierr)
      write(*,*) ierr

      call MPI_FILE_WRITE(mpi_fh, 
     % q3out, mpi_amount, MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, ierr)
      write(*,*) ierr

      call MPI_FILE_SET_ERRHANDLER(mpi_fh, ierr, ierr2)


      call MPI_FILE_CLOSE(mpi_fh,ierr)
      write(*,*) ierr
  
      end
