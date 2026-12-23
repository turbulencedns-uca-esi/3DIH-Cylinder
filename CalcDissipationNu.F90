!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CalcDissipationNu.F90                          !
!    CONTAINS: subroutine CalcDissipationNu               !
!                                                         !
!    PURPOSE: Compute the dissipation rates of kinetic    !
!     energy and of temperature variance: volume averages !
!     to nusse3.out, and (r,z) maps added to the          !
!     statistics                                          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     nusse3.out:  time,  Pr*<2 S:S>,  <|grad T|^2>
!     with S the rate-of-strain tensor. In a statistically steady state
!     they equal sqrt(Ra Pr)*<v_z T> and <T> respectively.
!
!     Each derivative is taken where the staggered grid gives it with two
!     points: normal strains at the cell centre, shear strains at the
!     cell edges, temperature gradient at the faces. The squares are then
!     shared among the cells around with the volume as weight. This is
!     the dissipation of the discrete viscous terms, so it keeps the
!     balances above without a truncation error of its own. At the walls
!     the derivative spans half a cell, hence the factors 2.

      subroutine CalcDissipationNu
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: qt,qr,qz,temp
      use stat_arrays
      implicit none
      integer :: i,j,k,ip
      real(dp) :: wrl,wru,wzl,wzu
      real(dp) :: s11,s22,s33,vrc,epsu,epst,vol,volt
      real(dp) :: my_sum(2),glob(2),sumu,sumt

      sumu=0.d0
      sumt=0.d0
!$OMP PARALLEL DO DEFAULT(SHARED) REDUCTION(+:sumu,sumt) &
!$OMP& PRIVATE(i,j,k,ip,wrl,wru,wzl,wzu,s11,s22,s33,vrc,epsu,epst,vol)
      do k=kstart,kend
!       share of the cell in the volume around its lower and upper faces
        wzl=0.5d0*udx3m(k)/udx3c(k)
        wzu=0.5d0*udx3m(k)/udx3c(k+1)
        do j=1,nr
          wrl=0.5d0*udx2m(j)/udx2c(j)*rc(j)/rm(j)
          wru=0.5d0*udx2m(j)/udx2c(j+1)*rc(j+1)/rm(j)
          epsu=0.d0
          epst=0.d0
          do i=1,nth
            ip=ipv(i)
!           normal strains
            vrc=(qr(i,j,k)+qr(i,j+1,k))*0.5d0*usrm(j)
            s11=(qt(ip,j,k)-qt(i,j,k))*dx1*usrm(j)+vrc*usrm(j)
            s22=(qr(i,j+1,k)-qr(i,j,k))*udx2rm(j)-vrc*usrm(j)
            s33=(qz(i,j,k+1)-qz(i,j,k))*udx3m(k)
            epsu=epsu+2.d0*(s11**2+s22**2+s33**2) &
!           shear strains at the edges of the cell
              +wrl*Srt(i,j,k)**2+wru*Srt(i,j+1,k)**2 &
              +wzl*Stz(i,j,k)**2+wzu*Stz(i,j,k+1)**2 &
              +wrl*(wzl*Srz(i,j,k)**2+wzu*Srz(i,j,k+1)**2) &
              +wru*(wzl*Srz(i,j+1,k)**2+wzu*Srz(i,j+1,k+1)**2)
!           temperature gradient at the faces
            epst=epst+((temp(ip,j,k)-temp(i,j,k))*dx1*usrm(j))**2 &
              +wrl*Gr(i,j,k)**2+wru*Gr(i,j+1,k)**2 &
              +wzl*Gz(i,j,k)**2+wzu*Gz(i,j,k+1)**2
          enddo
          vol=rm(j)*g2rm(j)*g3rm(k)
          sumu=sumu+epsu*vol
          sumt=sumt+epst*vol
          if(iostats.eq.1) then
            disste(j,k)=disste(j,k)+epsu/real(nth,dp)/ren
            dissth(j,k)=dissth(j,k)+epst/real(nth,dp)/pec
          endif
        enddo
      enddo
!$OMP END PARALLEL DO

      my_sum=(/ sumu,sumt /)
      call MPI_REDUCE(my_sum,glob,2,MDP,MPI_SUM,master, &
                      MPI_COMM_WORLD,ierr)
      if(myid.eq.master) then
        volt=1.d0/(pi*r0**2*alx3*dx1*dx2*dx3)
        write(92,'(3(1x,es22.14))') time,glob(1)*volt*pra,glob(2)*volt
      endif

      return

      contains

!     r d(v_theta/r)/dr + (1/r) d(v_r)/dtheta at theta face, r face jf
      real(dp) function Srt(ii,jf,kk)
      integer, intent(in) :: ii,jf,kk
      if(jf.eq.1) then
        Srt=0.d0
      else if(jf.eq.n2) then
        Srt=-2.d0*qt(ii,nr,kk)*udx2c(n2)*real(inslwr,dp)
      else
        Srt=rc(jf)*(qt(ii,jf,kk)*usrm(jf)-qt(ii,jf-1,kk)*usrm(jf-1)) &
            *udx2c(jf)+(qr(ii,jf,kk)-qr(imv(ii),jf,kk))*dx1*usrc(jf)**2
      endif
      end function Srt

!     d(v_theta)/dz + (1/r) d(v_z)/dtheta at theta face, z face kf
      real(dp) function Stz(ii,jj,kf)
      integer, intent(in) :: ii,jj,kf
      if(kf.eq.1) then
        Stz=2.d0*qt(ii,jj,1)*udx3c(1)*real(inslws,dp)
      else if(kf.eq.n3) then
        Stz=-2.d0*qt(ii,jj,nz)*udx3c(n3)*real(inslwn,dp)
      else
        Stz=(qt(ii,jj,kf)-qt(ii,jj,kf-1))*udx3c(kf) &
           +(qz(ii,jj,kf)-qz(imv(ii),jj,kf))*dx1*usrm(jj)
      endif
      end function Stz

!     d(v_r)/dz + d(v_z)/dr at r face jf, z face kf
      real(dp) function Srz(ii,jf,kf)
      integer, intent(in) :: ii,jf,kf
      Srz=0.d0
      if(jf.eq.1) return
      if(jf.eq.n2) then
        Srz=-2.d0*qz(ii,nr,kf)*udx2c(n2)*real(inslwr,dp)
      else if(kf.eq.1) then
        Srz=2.d0*qr(ii,jf,1)*usrc(jf)*udx3c(1)*real(inslws,dp)
      else if(kf.eq.n3) then
        Srz=-2.d0*qr(ii,jf,nz)*usrc(jf)*udx3c(n3)*real(inslwn,dp)
      else
        Srz=(qr(ii,jf,kf)-qr(ii,jf,kf-1))*usrc(jf)*udx3c(kf) &
           +(qz(ii,jf,kf)-qz(ii,jf-1,kf))*udx2c(jf)
      endif
      end function Srz

!     dT/dr at r face jf; adiabatic side wall
      real(dp) function Gr(ii,jf,kk)
      integer, intent(in) :: ii,jf,kk
      Gr=0.d0
      if(jf.gt.1.and.jf.lt.n2) &
        Gr=(temp(ii,jf,kk)-temp(ii,jf-1,kk))*udx2c(jf)
      end function Gr

!     dT/dz at z face kf
      real(dp) function Gz(ii,jj,kf)
      integer, intent(in) :: ii,jj,kf
      if(kf.eq.1) then
        Gz=2.d0*(temp(ii,jj,1)-denbs(ii,jj))*udx3c(1)
      else if(kf.eq.n3) then
        Gz=2.d0*(denbn(ii,jj)-temp(ii,jj,nz))*udx3c(n3)
      else
        Gz=(temp(ii,jj,kf)-temp(ii,jj,kf-1))*udx3c(kf)
      endif
      end function Gz

      end subroutine CalcDissipationNu
