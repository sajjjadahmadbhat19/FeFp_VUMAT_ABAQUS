   
      SUBROUTINE NEOHOOKCOMP(MYSTRESS,MYPROPS,MYDFGRD0,MYDFGRD1)

C	
      IMPLICIT NONE
      DOUBLE PRECISION :: Zero,One,Two,Three,Nine
      

      DOUBLE PRECISION :: MYSTRESS,MYPROPS,MYDFGRD0,MYDFGRD1
      DIMENSION MYSTRESS(3,3),MYPROPS(2),MYDFGRD0(3,3),MYDFGRD1(3,3)
	

	

	INTEGER :: i,j
	DOUBLE PRECISION :: DistortionGrad, BBar, StressTensor,
     1  Eye,C10,D1,DetDefGrad,Scale,TraceBBar
	DIMENSION DistortionGrad(3,3), BBar(3,3),
     1 StressTensor(3,3), Eye(3,3)
	
         Zero=0.0
         One=1.D0
         Two=2.D0
         Three=3.D0
         Nine=9.D0
         
	C10 = MYPROPS(1) ! First mechanical constant
	D1  = MYPROPS(2) ! Second mechanical constant
	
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
       
	! Define the distortion gradient
      Scale = (DetDefGrad)**(-One/Three)
      DO i = 1, 3
        DO j = 1, 3
          DistortionGrad(j,i) = Scale * MYDFGRD1(j,i)
        END DO
      END DO
      
      ! Define the deviatoric left Cauchy-Green deformation tensor
	BBar = MATMUL(DistortionGrad, TRANSPOSE(DistortionGrad)) 
      
      ! Trace of The deviatoric left Cauchy-Green deformation tensor
	TraceBBar = BBar(1,1) + BBar(2,2) + BBar(3,3)  
	
      ! Define Stress tensor 3*3
	StressTensor = (Two*C10/DetDefGrad)*(BBar-(TraceBBar/Three)*Eye)
     1 +(Two/D1)*(DetDefGrad-One)*Eye 
      
      ! Define Abaqus stress vector 6*1
	MYSTRESS = StressTensor
	
	
      RETURN
      END