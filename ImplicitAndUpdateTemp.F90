!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ImplicitAndUpdateTemp.F90                      !
!    CONTAINS: subroutine ImplicitAndUpdateTemp           !
!                                                         !
!    PURPOSE: Assemble the right-hand side of the         !
!     temperature equation (explicit terms, diffusion,    !
!     d(qt T)/dtheta) and call the implicit solver, which !
!     updates temp to the new time level                  !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ImplicitAndUpdateTemp
      use param
      use mpi_param, only: kstart,kend
      use local_arrays, only: temp,dq,hro,ruro,rhs
      implicit none
      integer :: ic,jc,kc,km,kp,jpp,jmm,ipp,imm
      real(dp) :: udx1,udx1q
      real(dp) :: dq31,dq32,dq33,dcq3,h31
      real(dp) :: aap,aac,aam
      real(dp) :: alpec,del1,del2,wlow,wupp

      alpec=al/pec
!
!     weight of the wall temperature in d2T/dz2 at the first and last
!     centres (the other weights are ap3ssk, ac3ssk, am3ssk)
!
      del1 = zm(1)-zz(1)
      del2 = zm(2)-zm(1)
      wlow = 2.d0/(del1*(del1+del2))
      del1 = zz(n3)-zm(nz)
      del2 = zm(nz)-zm(nz-1)
      wupp = 2.d0/(del1*(del1+del2))
!
!     compute the rhs of the factored equation at i+1/2,j+1/2,k+1/2
!
!$OMP PARALLEL DO DEFAULT(SHARED) &
!$OMP& PRIVATE(ic,jc,kc,km,kp,jpp,jmm,ipp,imm,udx1,udx1q) &
!$OMP& PRIVATE(dq31,dq32,dq33,dcq3,h31,aap,aac,aam)
      do kc=kstart,kend
        km=kmv(kc)
        kp=kpv(kc)
        do jc=1,nr
          jmm=jmv(jc)
          jpp=jpv(jc)
          aap=apscj(jc)
          aam=amscj(jc)
          aac=acscj(jc)
          udx1q=udx1qm(jc)
          udx1=dx1*usrm(jc)*0.25d0*al
          do ic=1,nth
            imm=imv(ic)
            ipp=ipv(ic)
!
!   11 second derivatives of temp
!
            dq31=(temp(ipp,jc,kc)-2.d0*temp(ic,jc,kc)+temp(imm,jc,kc)) &
                 *udx1q
!
!   22 second derivatives of temp
!
            dq32=temp(ic,jpp,kc)*aap+temp(ic,jc,kc)*aac &
                +temp(ic,jmm,kc)*aam
!
!   33 second derivatives of temp
!
            dq33=temp(ic,jc,kp)*ap3ssk(kc) &
                +temp(ic,jc,kc)*ac3ssk(kc) &
                +temp(ic,jc,km)*am3ssk(kc)
            if(kc.eq.1) dq33=dq33+wlow*denbs(ic,jc)
            if(kc.eq.nz) dq33=dq33+wupp*denbn(ic,jc)

            dcq3=dq31+dq32+dq33
!
!            1    d   T q_t
!           ---  -----------
!            r    d   t
!
            h31=(dq(ipp,jc,kc)*(temp(ipp,jc,kc)+temp(ic,jc,kc))- &
                 dq(ic,jc,kc)*(temp(ic,jc,kc)+temp(imm,jc,kc)) &
                )*udx1
!
!    right hand side, and update of the non-linear terms
!
            rhs(ic,jc,kc)=(ga*hro(ic,jc,kc)+ro*ruro(ic,jc,kc) &
                          +alpec*dcq3-h31)*dt
            ruro(ic,jc,kc)=hro(ic,jc,kc)
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO

      call SolveImpEqnUpdate_Temp

      return
      end subroutine ImplicitAndUpdateTemp
