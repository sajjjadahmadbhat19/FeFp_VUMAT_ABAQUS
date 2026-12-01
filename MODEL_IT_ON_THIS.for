   
      SUBROUTINE NEOHOOKCOMPOWENPLAST(MYSTRESS,MYPROPS,
     + MYDFGRD0,MYDFGRD1, 
     + bvecMY,bvecMY_t,alphavecMY,
     + alphavecMY_t,epscalarMY,epscalarMY_t)
C	
      IMPLICIT NONE

      DOUBLE PRECISION :: MYSTRESS,MYPROPS,MYDFGRD0,MYDFGRD1
      DIMENSION MYSTRESS(3,3),MYPROPS(2),MYDFGRD0(3,3),MYDFGRD1(3,3)
	
      LOGICAL :: EXPFLAG

      ! PLASTIC VARIABLES OLD AND NEW
      DOUBLE PRECISION:: bvecMY,bvecMY_t,alphavecMY,alphavecMY_t,
     + epscalarMY,epscalarMY_t,
     + Fdel,FINV,epsn,Ben,Betrial,epbartrial,syn,Phitrial,
     + pn1,sn1,een1,delgama,eps1,SddS,q,DetDefGrad
      DIMENSION bvecMY(6),bvecMY_t(6),alphavecMY(3),alphavecMY_t(3),
     + Fdel(3,3),FINV(3,3),epsn(3,3),Ben(3,3),Betrial(3,3),
     + pn1(3,3),sn1(3,3),een1(3,3)
	

	INTEGER :: i,j
	DOUBLE PRECISION :: Eye,Bbar,LOGBbar,strainHYD,
     + strainDEV,stressHYD,stressDEV
      DIMENSION Eye(3,3),Bbar(3,3),LOGBbar(3,3),
     + strainHYD(3,3),strainDEV(3,3),stressHYD(3,3),
     + stressDEV(3,3)





      DOUBLE PRECISION:: K,MU,sigY0,HH


      call inverse_3x3(MYDFGRD0,FINV)
      Fdel = matmul(MYDFGRD1,FINV)
      
      epsn(1,1) = bvecMY(1)
      epsn(1,2) = 0.5*bvecMY(4)
      epsn(1,3) = 0.5*bvecMY(6)
      epsn(2,1) = 0.5*bvecMY(4)
      epsn(2,2) = bvecMY(2)
      epsn(2,3) = 0.5*bvecMY(5)
      epsn(3,1) = 0.5*bvecMY(6)
      epsn(3,2) = 0.5*bvecMY(5)
      epsn(3,3) = bvecMY(3)

C  21	    FORMAT(E18.6)
C	        do i=1,3
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no') epsn(i,j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)



      CALL EXPMAP(Ben,EXPFLAG,epsn)

      Betrial = matmul(Fdel,matmul(Ben,transpose(Fdel)))

C  21	    FORMAT(E18.6)
C	        do i=1,3
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no') Betrial(i,j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)



	K = MYPROPS(1) ! First mechanical constant
	MU  = MYPROPS(2) ! Second mechanical constant
        sigY0 = 250.D0 ! Yield Stress 
        HH = 80E3

C  21	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,2
C                WRITE(*, FMT=21 ,advance = 'no') MYPROPS(j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)



      ! Define jacobin of deformation gradient
	 DetDefGrad = MYDFGRD1(1,1) * MYDFGRD1(2,2) * MYDFGRD1(3,3)
     1- MYDFGRD1(1,2) * MYDFGRD1(2,1) * MYDFGRD1(3,3)
     2+ MYDFGRD1(1,2) * MYDFGRD1(2,3) * MYDFGRD1(3,1)
     3+ MYDFGRD1(1,3) * MYDFGRD1(3,2) * MYDFGRD1(2,1)
     4- MYDFGRD1(1,3) * MYDFGRD1(3,1) * MYDFGRD1(2,2)
     5- MYDFGRD1(2,3) * MYDFGRD1(3,2) * MYDFGRD1(1,1)

      ! Define identity matrix
	do i = 1, 3
          do j = 1, 3
              Eye(i,j) = 0.D0  ! Initialize all elements to zero
          end do
          Eye(i,i) = 1.D0  ! Set diagonal elements to one
      end do

      
      ! THIS LINE BELOW WAS Bbar FOR JUST HYPERELASTIC MATERIAL
C	BBar = MATMUL(MYDFGRD1, TRANSPOSE(MYDFGRD1)) 

      ! FOR ELASTOPLASTIC WE HAVE TO USE Betrial OBTAINED ABOVE
      BBar = Betrial

      call LOGTENSOR(Bbar,LOGBbar)

      LOGBbar = 0.5D0*LOGBbar  ! THIS MAKES IT INTO STRAIN

C  21	    FORMAT(E18.6)
C	        do i=1,3
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no') LOGBbar(i,j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)

      ! DO THE TRIAL CALCULATIONS FIRST
      epbartrial = epscalarMY

C  21	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,1
C                WRITE(*, FMT=21 ,advance = 'no') epscalarMY
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)



      strainHYD=(1.D0/3)*(LOGBbar(1,1)+LOGBbar(2,2)+LOGBbar(3,3))*Eye

      strainDEV = LOGBbar - strainHYD

      stressHYD = K*strainHYD
      stressDEV = 2.D0*MU*strainDEV


C  21	    FORMAT(E18.6)
C	        do i=1,3
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no')  stressDEV(i,j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)

      syn = sigY0 + HH*epbartrial

      ! NOW WE ARE IN A POSITION TO CHECK YIELD CONDITION
      
      Phitrial = 0.D0
      Do i = 1,3
        DO j = 1,3
            Phitrial = Phitrial + stressDEV(i,j)*stressDEV(i,j)
        ENDDO
      ENDDO

      Phitrial = sqrt(3.D0*Phitrial) - syn     ! HERE IS THE YIELD CONDITION

      IF (Phitrial .LE. 0) THEN
         pn1 = stressHYD
         sn1 = stressDEV
         een1 = LOGBbar  ! HAVE TO MULTIPLY 2 HERE
         delgama = 0.D0
         eps1 = epscalarMY
      ELSE
         delgama = Phitrial/(3.D0*MU + HH)
         pn1 = stressHYD

          SddS = 0.D0
          Do i = 1,3
           DO j = 1,3
            SddS = SddS + stressDEV(i,j)*stressDEV(i,j)
           ENDDO
          ENDDO

          q = sqrt(3.D0*SddS)
          sn1 = (1 - delgama*3*MU/q)*stressDEV
          een1 = (1/(2.D0*MU))*sn1 + (1.D0/3)*strainHYD

          eps1  = epscalarMY + delgama

C  21	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,1
C                WRITE(*,*) 'YIELDED'
C              end do
C                WRITE(*,*) 
C         end do
C        WRITE(*,*)



      ENDIF





      MYSTRESS = sn1 + pn1

      MYSTRESS  = (1.D0/(DetDefGrad))*MYSTRESS


      alphavecMY_t = 0.D0

      epscalarMY_t = eps1

      bvecMY_t(1) = 2.0*een1(1,1)
      bvecMY_t(2) = 2.0*een1(2,2)
      bvecMY_t(3) = 2.0*een1(3,3)
      bvecMY_t(4) = 2.0*(een1(1,2)+een1(2,1))
      bvecMY_t(5) = 2.0*(een1(2,3)+een1(3,2))
      bvecMY_t(6) = 2.0*(een1(1,3)+een1(3,1))





      RETURN
      END


   

