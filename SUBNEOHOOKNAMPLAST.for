   
      SUBROUTINE NEOHOOKCOMPNAMPLAST(MYSTRESS,MYPROPS,MYDFGRD0,MYDFGRD1,
     1 bvec,bvec_t,alphavec,alphavec_t,epscalar,epscalar_t)

	use diag3x3
C	
      IMPLICIT NONE
      DOUBLE PRECISION :: Zero,One,Two,Three,Nine
      

      DOUBLE PRECISION :: MYSTRESS,MYPROPS,MYDFGRD0,MYDFGRD1
      DIMENSION MYSTRESS(3,3),MYPROPS(2),MYDFGRD0(3,3),MYDFGRD1(3,3)
	


      ! HISTORY IN AND OUT
      DOUBLE PRECISION :: bvec,bvec_t,alphavec,
     1 alphavec_t,epscalar,epscalar_t
      DIMENSION bvec(6),bvec_t(6),alphavec(3),
     1 alphavec_t(3)

      
	INTEGER :: i,j,K,KB,KC,err
	DOUBLE PRECISION :: DistortionGrad, BBar, StressTensor,
     1  Eye,lambda,mu,DetDefGrad,Scale,TraceBBar,
     2 D,wsort,wsorted,w,TMP,EPS,EA,EB,EC,
     3 D1,D2,DA,M,b,deps,sigtr,w1,wsortref,BBar2,
     4 VMAT,Finv,delf,bmat,SOT,eta,Iden,etat,
     5 beta,H,Y0,two3,stwo3,ftol,fyld,sig,stress,
     6 mygamma,N,EXPdeps
	DIMENSION DistortionGrad(3,3), BBar(3,3),
     1 StressTensor(3,3), Eye(3,3),D(3,3),
     2 wsort(3),wsorted(3),w(3),M(6,3),b(6),
     3 deps(3),sigtr(3),w1(3),wsortref(3),BBar2(3,3),
     4 VMAT(3,3),Finv(3,3),delf(3,3),bmat(3,3),SOT(3,3),
     5 eta(3),Iden(3),sig(3),stress(6),N(3),EXPdeps(3)
	
         Zero=0.0
         One=1.D0
         Two=2.D0
         Three=3.D0
         Nine=9.D0
         
	lambda = MYPROPS(1) ! First mechanical constant
	mu  = MYPROPS(2) ! Second mechanical constant
      beta = 0.D0
      H = 20E3
      Y0 = 4E2

      two3 = 2.0/3.0

      stwo3=sqrt(two3)

      ftol = Y0*1E-6



      D(1,1) = lambda + 2.0*mu
      D(1,2) = lambda
      D(1,3) = lambda
      D(2,1) = lambda
      D(2,2) = lambda + 2.0*mu
      D(2,3) = lambda
      D(3,1) = lambda
      D(3,2) = lambda
      D(3,3) = lambda + 2.0*mu


	
      ! Define identity matrix
	do i = 1, 3
          do j = 1, 3
              Eye(i,j) = Zero  ! Initialize all elements to zero
          end do
          Eye(i,i) = One  ! Set diagonal elements to one
      end do
      
      ! Define jacobin of deformation gradient
	 DetDefGrad = MYDFGRD1(1,1) * MYDFGRD1(2,2) * MYDFGRD1(3,3)
     1- MYDFGRD1(1,2) * MYDFGRD1(2,1) * MYDFGRD1(3,3)
     2+ MYDFGRD1(1,2) * MYDFGRD1(2,3) * MYDFGRD1(3,1)
     3+ MYDFGRD1(1,3) * MYDFGRD1(3,2) * MYDFGRD1(2,1)
     4- MYDFGRD1(1,3) * MYDFGRD1(3,1) * MYDFGRD1(2,2)
     5- MYDFGRD1(2,3) * MYDFGRD1(3,2) * MYDFGRD1(1,1)
       


      ! Calculate delF first
      call inverse_3x3(MYDFGRD0,Finv)
      delf = matmul(MYDFGRD1,Finv)

      ! get bmat from history - previous step
      bmat(1,1) = bvec(1)
      bmat(1,2) = bvec(4)
      bmat(1,3) = bvec(6)
      bmat(2,1) = bvec(4)
      bmat(2,2) = bvec(2)
      bmat(2,3) = bvec(5)
      bmat(3,1) = bvec(6)
      bmat(3,2) = bvec(5)
      bmat(3,3) = bvec(3)

      SOT = matmul(delf,matmul(bmat,transpose(delf)))
      bmat = SOT

      b(1) = bmat(1,1)
      b(2) = bmat(2,2)
      b(3) = bmat(3,3)
      b(4) = bmat(1,2)
      b(5) = bmat(2,3)
      b(6) = bmat(1,3)

      call svdcmp(bmat,3,3,3,3,w,VMAT,err)  ! Remember IT destroys bmat, the input matrix

      w1 = w
      call sort_bubble(3,w1,wsorted)

       ! KEEP THE REFERENCE COPY OF SORTED EIGEN VALUES FOR COMPARISON
       wsortref = wsorted
       TMP=-1.D0
       EPS=1E-14
       if (abs(wsortref(1)-wsortref(3)) < EPS)then  ! Use Reference to compare
        wsorted(1)=wsorted(1)+TMP*EPS
        wsorted(3)=wsorted(3)-TMP*EPS
       elseif (abs(wsortref(1)-wsortref(2)) < EPS) then ! It may be the case that 2 are close one is away
        wsorted(1) = wsorted(1)+TMP*EPS  ! PULL THE LOWEST ONE BELOW
       elseif (abs(wsortref(2)-wsortref(3)) < EPS) then
        wsorted(3) = wsorted(3)-TMP*EPS  ! PUSH THE HIGHEST ONE UP
       else                            ! ALL OF THEM MAY BE SUFFICIENTLY APART
            wsorted(1) = wsorted(1)   ! DO NOTHING
       endif
     


      DO K=1,3
        KB=1+MOD(K,3)
        KC=1+MOD(KB,3)
        EA=wsorted(K)
        EB=wsorted(KB)
        EC=wsorted(KC)
        D1=EB-EA
        D2=EC-EA
        DA = 1.D0 / (D1 * D2)


        M(1,K)=((b(1)-EB)*(b(1)-EC)+
     &   b(4)*b(4)+b(6)*b(6))*DA

        M(2,K)=((b(2)-EB)*(b(2)-EC) + 
     &   b(4)*b(4)+b(5)*b(5))*DA

        M(3,K)=((b(3)-EB)*(b(3)-EC) + 
     &   b(5)*b(5)+b(6)*b(6))*DA

        M(4,K)=(b(4)*(b(1)-EB+b(2)-EC)+b(5)*b(6))*DA

        M(5,K)=(b(5)*(b(2)-EB+b(3)-EC)+b(4)*b(6))*DA

        M(6,K)=(b(6)*(b(3)-EB+b(1)-EC)+b(4)*b(5))*DA


      ENDDO

      ! Sort them again in original form, We dont want stresses from modified 
      ! Eigen values, Only the M matrix, Stresses should come from original 
      ! Eigen values
      w1 = w
      call sort_bubble(3,w1,wsorted)


      DO i = 1,3
        deps(1) = 0.5*log(wsorted(1))
        deps(2) = 0.5*log(wsorted(2))
        deps(3) = 0.5*log(wsorted(3))
      END DO

      ! Now that we have trial strain in prinvipal directions

      ! sigtr = D*deps;            !   trial principal stress
      sigtr = matmul(D,deps)

      ! Make an Identity in Principal space
      Iden(1) = 1.D0
      Iden(2) = 1.D0
      Iden(3) = 1.D0
      ! eta = sigtr - alpha - sum(sigtr)*Iden/3; ! shifted stress
      eta = sigtr - alphavec - sum(sigtr)*Iden/3.0

      ! etat = norm(eta);      ! norm of eta
      etat = sqrt(eta(1)**2 + eta(2)**2 + eta(3)**2)

      ! fyld = etat - stwo3*(Y0+(1-beta)*H*ep);   !  trial yield function
      fyld = etat - stwo3*(Y0+(1-beta)*H*epscalar) ! based on previous epscaler

      if (fyld < ftol) then                         ! yield test
        sig = sigtr                                 ! trial states are final 
        stress = matmul(M,sig)                      ! stress (6x1)
        ! Below is an interesting variable update
        ! Below is an interesting variable update
        bvec_t = b                           ! NOT bvec but b, Since this represents elastic strain, IT GOT UPDATED TO b above

        alphavec_t = alphavec                ! THIS IS PLASTIC VARIABLE , SO THE PREVIOUS ONE
        epscalar_t = epscalar                ! THIS IS ALSO PLASTIC VARIABLE , SO THE PREVIOUS ONE
      else
        mygamma = fyld/(2*mu + two3*H)                !plastic consistency param
        epscalar_t = epscalar + mygamma*stwo3         !updated eff. plastic strain
        N = eta/etat                                !unit vector normal to f
        deps = deps - mygamma*N                       !updated elastic strain
        sig = sigtr - 2*mu*mygamma*N                  !updated stress
        alphavec_t = alphavec + two3*beta*H*mygamma*N !updated back stress
        stress = matmul(M,sig)                             !stress (6x1)

        EXPdeps(1) = exp(2.0*deps(1))             !GET actual elastic stretchs from log
        EXPdeps(2) = exp(2.0*deps(2))             !GET actual elastic stretchs from log
        EXPdeps(3) = exp(2.0*deps(3))             !GET actual elastic stretchs from log

        bvec_t = matmul(M,EXPdeps)              !updated elastic left C-G

      endif


      MYSTRESS(1,1) = stress(1)
      MYSTRESS(1,2) = stress(4)
      MYSTRESS(1,3) = stress(6)
      MYSTRESS(2,1) = stress(4)
      MYSTRESS(2,2) = stress(2)
      MYSTRESS(2,3) = stress(5)
      MYSTRESS(3,1) = stress(6)
      MYSTRESS(3,2) = stress(5)
      MYSTRESS(3,3) = stress(3)















      
      ! Define the deviatoric left Cauchy-Green deformation tensor
!	BBar = MATMUL(MYDFGRD1, TRANSPOSE(MYDFGRD1)) 
!      b(1) = BBar(1,1)
!      b(2) = BBar(2,2)
!      b(3) = BBar(3,3)
!      b(4) = BBar(1,2)
!      b(5) = BBar(2,3)
!      b(6) = BBar(1,3)



C      call eigval3x3(0.5D0*(BBar+transpose(BBar)),w)
!       call eigval3x3(BBar,w)

!       BBar2 = Bbar 

!       call svdcmp(Bbar2,3,3,3,3,w,VMAT,err)

!       w1 = w
!       call sort_bubble(3,w1,wsorted)
       ! Sorts in Ascending Order lik

       ! Check if you have NaN then Do it again perturbed

C      DO i = 1,3
C            if (ISNAN(w(i)))then
C                  BBar = BBar + (1E-8)*Eye
C                  call eigval3x3(BBar,w)
C                  w1 = w
C                  call sort_bubble(3,w1,wsorted)
C                  exit
C            endif
C      Enddo


C  21	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no') w(j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*) 'SORTED BELOW'






C  22	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,3
C                WRITE(*, FMT=22 ,advance = 'no') wsorted(j)
C              end do
C                WRITE(*,*) 
C         end do
C        WRITE(*,*) 



C       TMP=-1.D0
C       EPS=1E-14
C      do i=1,2
C       if (abs(wsorted(1)-wsorted(3)) < EPS)then
C        wsorted(i)=wsorted(i)+TMP*EPS
C        TMP=-1.D0*TMP
C       endif
C      enddo

C      if (abs(wsorted(1)-wsorted(2)) < EPS) then
C        wsort(2) = wsort(2) + EPS
C      endif

C      if (abs(wsorted(2)-wsorted(3)) < EPS)then
C        wsorted(2) = wsorted(2) + EPS
C      endif


       ! KEEP THE REFERENCE COPY OF SORTED EIGEN VALUES FOR COMPARISON
!       wsortref = wsorted
!       TMP=-1.D0
!       EPS=1E-14
!       if (abs(wsortref(1)-wsortref(3)) < EPS)then  ! Use Reference to compare
!        wsorted(1)=wsorted(1)+TMP*EPS
!        wsorted(3)=wsorted(3)-TMP*EPS
!       elseif (abs(wsortref(1)-wsortref(2)) < EPS) then ! It may be the case that 2 are close one is away
!        wsorted(1) = wsorted(1)+TMP*EPS  ! PULL THE LOWEST ONE BELOW
!       elseif (abs(wsortref(2)-wsortref(3)) < EPS) then
!        wsorted(3) = wsorted(3)-TMP*EPS  ! PUSH THE HIGHEST ONE UP
!       else                            ! ALL OF THEM MAY BE SUFFICIENTLY APART
!            wsorted(1) = wsorted(1)   ! DO NOTHING
!       endif
     


!      DO K=1,3
!        KB=1+MOD(K,3)
!        KC=1+MOD(KB,3)
!        EA=wsorted(K)
!        EB=wsorted(KB)
!        EC=wsorted(KC)
!        D1=EB-EA
!        D2=EC-EA
!        DA = 1.D0 / (D1 * D2)


C  22	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,1
C                WRITE(*, FMT=22 ,advance = 'no') DA
C              end do
C                WRITE(*,*) 
C         end do
C        WRITE(*,*) 

C  23	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,1
C                WRITE(*, FMT=23 ,advance = 'no') D2
C              end do
C                WRITE(*,*) 
C         end do
C        WRITE(*,*) 


!        M(1,K)=((b(1)-EB)*(b(1)-EC)+
!     &   b(4)*b(4)+b(6)*b(6))*DA

!        M(2,K)=((b(2)-EB)*(b(2)-EC) + 
!     &   b(4)*b(4)+b(5)*b(5))*DA

!        M(3,K)=((b(3)-EB)*(b(3)-EC) + 
!     &   b(5)*b(5)+b(6)*b(6))*DA

!        M(4,K)=(b(4)*(b(1)-EB+b(2)-EC)+b(5)*b(6))*DA

!        M(5,K)=(b(5)*(b(2)-EB+b(3)-EC)+b(4)*b(6))*DA

!        M(6,K)=(b(6)*(b(3)-EB+b(1)-EC)+b(4)*b(5))*DA


!      ENDDO
      
      ! WE HAVE MADE ADDITIONS TO wsort TO OBTAIN M MATRIX
      ! THAT IS DONE SO THAT M IS WELL DEFINED AND WELL CONDITIONED
      ! BUT FOR STRESS CALCULATIONS WE NEED TO USE ORIGINAL EIGEN VALUES
      ! JUST THAT M IS BASED ON SORTED ORDER, SO WE NEED TO SORT EIGEN
      ! VALUES AGAIN
!      w1 = w
!      call sort_bubble(3, w1, wsorted)   ! Sorts in Ascending order like matlab



!      DO i = 1,3
!        deps(1) = 0.5*log(wsorted(1))
!        deps(2) = 0.5*log(wsorted(2))
!        deps(3) = 0.5*log(wsorted(3))
!      END DO

C  22	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,3
C                WRITE(*, FMT=22 ,advance = 'no') deps(j)
C              end do
C                WRITE(*,*) 
C         end do
C        WRITE(*,*) 


!      sigtr = matmul(D,deps)


C  22	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,3
C                WRITE(*, FMT=22 ,advance = 'no') sigtr(j)
C              end do
C                WRITE(*,*) 
C         end do
C        WRITE(*,*) 



      ! Trace of The deviatoric left Cauchy-Green deformation tensor
C	TraceBBar = BBar(1,1) + BBar(2,2) + BBar(3,3)  
	
      ! Define Stress tensor 3*3
C	StressTensor = (Two*C10/DetDefGrad)*(BBar-(TraceBBar/Three)*Eye)
C     1 +(Two/D1)*(DetDefGrad-One)*Eye 
      
      ! Define Abaqus stress vector 6*1
!	b = matmul(M,sigtr) 

C  21	    FORMAT(E18.6)
C	        do i=1,6
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no') M(i,j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)



!      MYSTRESS(1,1) = b(1)
!      MYSTRESS(1,2) = b(4)
!      MYSTRESS(1,3) = b(6)
!      MYSTRESS(2,1) = b(4)
!      MYSTRESS(2,2) = b(2)
!      MYSTRESS(2,3) = b(5)
!      MYSTRESS(3,1) = b(6)
!      MYSTRESS(3,2) = b(5)
!      MYSTRESS(3,3) = b(3)
	

      MYSTRESS = (1.D0/DetDefGrad)*MYSTRESS
	
      RETURN
      END