      subroutine phcalcTP
      use param
      use lapack_blas
      use matrix_transpose
      use mpi_param, only: istart,iend,kstart,kend
      use local_arrays, only: dph
      implicit none
      EXTERNAL  DGEMM
      real, allocatable, dimension(:,:,:) :: dpht
      real, dimension(m2):: amjl,acjl,apjl,drhs
      double precision, dimension(m2,m3):: yfisl
      double precision, dimension(m2,m3):: hmn
      double precision, dimension(m3,m2):: hmnt,vmn
      double precision :: alf1,bet1
      integer,parameter :: n1mh = m1m/2 + 1
      integer :: i,j,k,aerr,info
      integer :: phpiv(n2m)
      real ::  appph(n2m-2)
c           
cm=====================================================
      alf1 = 1.0d0
      bet1 = 0.0d0
cm=====================================================

      do k=kstart,kend
!$OMP  PARALLEL
!$OMP$ DEFAULT(SHARED)
!$OMP$ PRIVATE(xa,xr,i,j)
!$OMP  DO
       do j=1,n2m
        do i=1,n1m
         xr(i)=dph(i,j,k)
        end do

        call dfftw_execute_dft_r2c(fwd_plan,xr,xa)

        do i=1,n1mh
         dph(i,j,k)=real(xa(i)/n1m)
        end do

        do i=1,n1mh
         dph(i+n1mh,j,k)=aimag(xa(i)/n1m)
        end do
       end do
!$OMP  END DO
!$OMP  END PARALLEL
      end do

cm=================================================================
!******Transpose dph in Z-Phi plane********************************

       allocate(dpht(istart:iend,1:n2,1:n3), STAT=aerr)
       dpht=0.d0
        
       call PackZ_UnpackPhi(n1,n2,n3,dph,dpht)
cm==================================================================
c     inversion of the matrix in the x2 and x3 directions (real part)
cm      call cpu_time(start)
c

cm      do i=1,n1+1
      do i=istart,iend
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(j,k)
        do j=1,n2m
          do k=1,n3m
            yfisl(j,k)=dpht(i,j,k)
          end do
        end do
!$OMP END PARALLEL DO 
c****************************************************************

      call DGEMM('n','t',n2m,n3m,n3m,alf1,yfisl,m2,zmmt,m3,bet1,hmn,m2)
      
!$OMP  PARALLEL DO DEFAULT(SHARED) 
!$OMP$ PRIVATE(j,k,amjl,acjl,apjl,drhs)
!$OMP$ PRIVATE(appph,phpiv,info)
      do k = 1, n3m
        do j = 1, n2m
          amjl(j)=amphj(j)
          apjl(j)=apphj(j)
          acjl(j)=acphj(i,j)+ wr(k)
          drhs(j) = hmn(j,k)
        end do

         call dgttrf(n2m,amjl(2:n2m),acjl,apjl(1:(n2m-1)),
     & appph,phpiv,info)

         call dgttrs('N',n2m,1,amjl(2:n2m),acjl,apjl(1:(n2m-1)),
     & appph,phpiv,drhs,n2m,info)

        do j = 1,n2m
          vmn(k,j) = drhs(j)
        end do
      end do
!$OMP END PARALLEL DO  

      call DGEMM('n','n',n3m,n2m,n3m,alf1,zmm,m3,vmn,m3,bet1,hmnt,m3)

c****************************************************************
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(j,k)
        do j=1,n2m
          do k=1,n3m
            dpht(i,j,k)=hmnt(k,j)
          end do
        end do
!$OMP END PARALLEL DO     
      end do
c
c****************************************************************
!********** Transpose back to original***************************
      dph=0.d0
      call PackPhi_UnpackZ(n1,n2,n3,dpht,dph)
      deallocate(dpht)
c================================================================
c   inverse fft applied to the phi x1 direction
c   from wave number space to physical space
c    
      do k=kstart,kend
!$OMP  PARALLEL
!$OMP$ DEFAULT(SHARED)
!$OMP$ PRIVATE(xa,xr,i,j)
!$OMP  DO
       do j=1,n2m
        do i=1,n1mh
         xa(i)=cmplx(dph(i,j,k),dph(i+n1mh,j,k))
        end do
      
        call dfftw_execute_dft_c2r(bck_plan,xa,xr)

        do i=1,n1m
         dph(i,j,k)=xr(i)
        end do
       end do
!$OMP  END DO
!$OMP  END PARALLEL
      end do

      return
      end
