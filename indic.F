
************************************************************************
c
c     in this subroutine the indices ip,im,jp,jm,kp,km are calculated.
c     the indices jpc,jup,jmc,jum,kpc,kup,kmc,kum are indices 
c     for the walls
c
      subroutine indic
      use param
      implicit none
      integer :: i
      integer :: ic,ip,jc,kc
c
c
c   azimuthal direction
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

      do ic=1,m1+1
       imhv(ic)=mod(ic,n1m/2+1)
       if (imhv(ic).eq.0) imhv(ic)=n1m/2+1
      end do
c
c   streamwise direction
c
      do 4 kc=1,n3m
        kmv(kc)=kc-1
        kpv(kc)=kc+1
        if(kc.eq.1) kmv(kc)=kc
        if(kc.eq.n3m) kpv(kc)=kc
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
      return
      end
c
