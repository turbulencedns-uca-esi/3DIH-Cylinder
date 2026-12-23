!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: CalcPlateNu.F90                                !
!    CONTAINS: subroutine CalcPlateNu                     !
!                                                         !
!    PURPOSE: Compute the mean, maximum and minimum       !
!     temperature, and the mean of -dT/dz at the lower    !
!     and upper walls (nusse2.out). In a steady state     !
!     upper - lower = height, the heat released inside    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcPlateNu
      use param
      use mpih
      use mpi_param, only: kstart,kend
      use local_arrays, only: temp
      implicit none
      integer :: ic,jc,kc
      real(dp) :: my_sum(4),glob(4),my_ext(2),ext(2)
      real(dp) :: tmax_,tmin_,tt,vol,fac2,surf
      real(dp) :: del1,del2,del1n,del2n,grlow,grupp

      tmax_=-huge(1.d0)
      tmin_=huge(1.d0)
      tt=0.d0
      vol=0.d0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ic,jc,kc,fac2) &
!$OMP& REDUCTION(max:tmax_) REDUCTION(min:tmin_) REDUCTION(+:tt,vol)
      do kc=kstart,kend
        do jc=1,nr
          fac2=rm(jc)*g2rm(jc)*g3rm(kc)
          do ic=1,nth
            tmax_=max(tmax_,temp(ic,jc,kc))
            tmin_=min(tmin_,temp(ic,jc,kc))
            tt=tt+temp(ic,jc,kc)*fac2
            vol=vol+fac2
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO
!
!     wall gradient from the parabola through the wall value and the
!     first two centres
!
      del1=zm(1)-zz(1)
      del2=zm(2)-zz(1)
      del1n=zz(n3)-zm(nz)
      del2n=zz(n3)-zm(nz-1)
      grlow=0.d0
      grupp=0.d0
      do jc=1,nr
        fac2=rm(jc)*g2rm(jc)/(dx1*dx2)
        do ic=1,nth
          if(kstart.eq.1) grlow=grlow+fac2* &
             ((temp(ic,jc,1)-denbs(ic,jc))/del1**2 &
             -(temp(ic,jc,2)-denbs(ic,jc))/del2**2)/(1.d0/del1-1.d0/del2)
          if(kend.eq.nz) grupp=grupp+fac2* &
             ((temp(ic,jc,nz)-denbn(ic,jc))/del1n**2 &
             -(temp(ic,jc,nz-1)-denbn(ic,jc))/del2n**2) &
             /(1.d0/del1n-1.d0/del2n)
        enddo
      enddo

      my_sum=(/ tt,vol,grlow,grupp /)
      my_ext=(/ tmax_,-tmin_ /)
      call MPI_REDUCE(my_sum,glob,4,MDP,MPI_SUM,master, &
                      MPI_COMM_WORLD,ierr)
      call MPI_REDUCE(my_ext,ext,2,MDP,MPI_MAX,master, &
                      MPI_COMM_WORLD,ierr)
      if(myid.eq.master) then
        densm=glob(1)/glob(2)
        denmax=ext(1)
        denmin=-ext(2)
        surf=pi*r0**2
        write(97,'(3(1x,es22.14))') time,-glob(3)/surf,glob(4)/surf
      endif

      return
      end subroutine CalcPlateNu
