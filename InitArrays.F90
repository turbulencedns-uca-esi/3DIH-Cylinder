!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: InitArrays.F90                                 !
!    CONTAINS: subroutines InitArrays, DeallocateArrays   !
!                                                         !
!    PURPOSE: Allocate all arrays and set them to zero,   !
!     and free the 3D ones at the end                     !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine InitArrays
      use param
      use lapack_blas
      use local_arrays
      use stat_arrays
      use mpi_param, only: kstart,kend
      implicit none
!
!     grid, metric factors and coefficients
!
      allocate(thetac(n1),thetam(n1))
      allocate(rc(n2),rm(n2),g2rc(n2),g2rm(n2))
      allocate(zz(n3),zm(n3),g3rc(n3),g3rm(n3))
      thetac=0.d0; thetam=0.d0
      rc=0.d0; rm=0.d0; g2rc=0.d0; g2rm=0.d0
      zz=0.d0; zm=0.d0; g3rc=0.d0; g3rm=0.d0

      allocate(udx2rm(n2),udx1vis1(n2),udx2c(n2),udx1vis2(n2))
      allocate(usrm(n2),usrc(n2),udx1qc(n2),udx1qm(n2),udx2m(n2))
      allocate(rmsg2rm(n2))
      allocate(udx3c(n3),udx3m(n3))

      allocate(imv(n1),ipv(n1),isym(n1))
      allocate(jmv(n2),jmc(n2),jpv(n2),jpc(n2))
      allocate(kmc(n3),kpc(n3),kmv(n3),kpv(n3))

      allocate(ap1j(n2),ac1j(n2),am1j(n2))
      allocate(ap2j(n2),ac2j(n2),am2j(n2))
      allocate(ap2je(n2),ac2je(n2),am2je(n2))
      allocate(ap3j(n2),ac3j(n2),am3j(n2))
      allocate(apscj(n2),acscj(n2),amscj(n2))
      allocate(ap3ck(n3),ac3ck(n3),am3ck(n3))
      allocate(ap3sk(n3),ac3sk(n3),am3sk(n3))
      allocate(ap3ssk(n3),ac3ssk(n3),am3ssk(n3))
!
!     Poisson solver
!
      allocate(ak1(n1mh),acphj(n1+1,n2))
      allocate(amphj(n2),apphj(n2),acphjj(n2))
      allocate(amphk(n3),acphk(n3),apphk(n3))
      allocate(xr(nth),xa(n1mh))
      allocate(wr(n3),zmm(n3,n3),zmmt(n3,n3))

      allocate(denbs(n1,n2),denbn(n1,n2))
!
!     3D arrays with ghost planes
!
      allocate(qt(1:n1,1:n2,kstart-1:kend+1))
      allocate(qr(1:n1,1:n2,kstart-1:kend+1))
      allocate(qz(1:n1,1:n2,kstart-1:kend+1))
      allocate(temp(1:n1,1:n2,kstart-1:kend+1))
      allocate(dq(1:n1,1:n2,kstart-1:kend))
      allocate(pr(1:n1,1:n2,kstart-1:kend))
!     n1+1 rows for the real and imaginary parts of the theta modes
      allocate(dph(1:n1+1,1:n2,kstart-1:kend+1))
      qt=0.d0; qr=0.d0; qz=0.d0; temp=0.d0
      dq=0.d0; pr=0.d0; dph=0.d0
!
!     3D arrays without ghost planes
!
      allocate(rhs(1:n1,1:n2,kstart:kend))
      allocate(ru1(1:n1,1:n2,kstart:kend))
      allocate(ru2(1:n1,1:n2,kstart:kend))
      allocate(ru3(1:n1,1:n2,kstart:kend))
      allocate(ruro(1:n1,1:n2,kstart:kend))
      allocate(qcap(1:n1,1:n2,kstart:kend))
      allocate(hro(1:n1,1:n2,kstart:kend))
      rhs=0.d0; ru1=0.d0; ru2=0.d0; ru3=0.d0
      ruro=0.d0; qcap=0.d0; hro=0.d0
!
!     statistics on the (r,z) plane
!
      if(iostats.eq.1) then
        allocate(q1_me(nr,kstart:kend),q1_rms(nr,kstart:kend))
        allocate(q2_me(nr,kstart:kend),q2_rms(nr,kstart:kend))
        allocate(q3_me(nr,kstart:kend),q3_rms(nr,kstart:kend))
        allocate(dens_me(nr,kstart:kend),dens_rms(nr,kstart:kend))
        allocate(densq3_me(nr,kstart:kend))
        allocate(disste(nr,kstart:kend),dissth(nr,kstart:kend))
        q1_me=0.d0; q2_me=0.d0; q3_me=0.d0; dens_me=0.d0
        q1_rms=0.d0; q2_rms=0.d0; q3_rms=0.d0; dens_rms=0.d0
        densq3_me=0.d0; disste=0.d0; dissth=0.d0
        timeint_cdsp=0
      endif

      return
      end subroutine InitArrays

      subroutine DeallocateArrays
      use local_arrays
      use stat_arrays
      use mpi_param
      implicit none
      deallocate(qt,qr,qz,temp,pr,dq,dph)
      deallocate(rhs,ru1,ru2,ru3,ruro,qcap,hro)
      deallocate(counti,countj,countk,offseti,offsetj,offsetk)
      if(allocated(q1_me)) deallocate(q1_me,q2_me,q3_me,dens_me, &
        q1_rms,q2_rms,q3_rms,dens_rms,densq3_me,disste,dissth)
      return
      end subroutine DeallocateArrays
