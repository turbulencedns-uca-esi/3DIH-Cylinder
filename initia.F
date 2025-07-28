
c***********************************************************************
      subroutine initia
      use param
      use local_arrays
      implicit none
      integer :: j,k
      
cm=================================
      q1=0.d0
      q2=0.d0
      q3=0.d0
      dens=1.d0
      pr=0.d0
      dph=0.d0
      rhs=0.d0
      dq=0.d0
      ru1=0.d0
      ru2=0.d0
      ru3=0.d0
      ruro=0.d0
      qcap=0.d0
      hro=0.d0
cm==================================         
cm!$OMP  PARALLEL DO
cm!$OMP$ SHARED(pr,dens,q1,q2,q3,dq,ru1,ru2,ru3,ruro,hro,rhs,dph,qcap)
cm!$OMP$ PRIVATE(i,j,k,iadd)
cm      do 4 k=1,m3   
cm        do 4 j=1,m2
cm          do 4 i=1,m1  
cm            pr(i,j,k)=0.  
cm            dens(i,j,k)=1.  
cm            q1(i,j,k)=0.   
cm            q2(i,j,k)=0.  
cm            q3(i,j,k)=0. 
cm            dq(i,j,k)=0. 
cm            ru1(i,j,k)=0.
cm            ru2(i,j,k)=0.
cm            ru3(i,j,k)=0.
cm            ruro(i,j,k)=0. 
cm            hro(i,j,k)=0.
cm            iadd = i + (j-1)*m1+(k-1)*m1*m2
cm            rhs(iadd) = 0.
cm            dph(i,j,k) = 0.
cm            qcap(i,j,k) = 0.
cm    4 continue
cm!$OMP  END PARALLEL DO

      do j=1,n2
        amscj(j) = 0.d0
        acscj(j) = 0.d0
        apscj(j) = 0.d0
        rc(j) = 0.d0
        rm(j) = 0.d0
        g2rc(j) = 0.d0
        g2rm(j) = 0.d0
      end do
      do k=1,n3
        am3ssk(k) = 0.d0
        ac3ssk(k) = 0.d0
        ap3ssk(k) = 0.d0
        zz(k) = 0.d0
        zm(k) = 0.d0
        g3rc(k) = 0.d0
        g3rm(k) = 0.d0
      end do
      return 
      end   
