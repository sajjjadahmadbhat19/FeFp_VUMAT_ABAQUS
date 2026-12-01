      include 'diag3x3.for'
      include 'SUBNEOHOOK.for'
      include 'SUBNEOHOOKNAM.for'
      include 'SUBNEOHOOKNAMPLAST.for'
c===================================================================
c     User defined materials, custom consitutive models here!      c
c           Detailed formulas in Equation.pdf                      c
c===================================================================
c-------------------------------------------------------------------
       subroutine vumat(
C Read only (unmodifiable) variables -
     1 nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2 stepTime, totalTime, dt, cmname, coordMp, charLength,
     3 props, density, strainInc, relSpinInc,
     4 tempOld, stretchOld, defgradOld, fieldOld,
     5 stressOld, stateOld, enerInternOld, enerInelasOld,
     6 tempNew, stretchNew, defgradNew, fieldNew,
C Write only (modifiable) variables -
     7 stressNew, stateNew, enerInternNew, enerInelasNew)
C
       include 'vaba_param.inc'
       dimension props(nprops), density(nblock), coordMp(nblock,*),
     1 charLength(nblock), strainInc(nblock,ndir+nshr),
     2 relSpinInc(nblock,nshr), tempOld(nblock),
     3 stretchOld(nblock,ndir+nshr), 
     4 defgradOld(nblock,ndir+nshr+nshr),
     5 fieldOld(nblock,nfieldv), stressOld(nblock,ndir+nshr),
     6 stateOld(nblock,nstatev), enerInternOld(nblock),
     7 enerInelasOld(nblock), tempNew(nblock),
     8 stretchNew(nblock,ndir+nshr),
     9 defgradNew(nblock,ndir+nshr+nshr),
     1 fieldNew(nblock,nfieldv),
     2 stressNew(nblock,ndir+nshr), stateNew(nblock,nstatev),
     3 enerInternNew(nblock), enerInelasNew(nblock)
C       

       parameter(num_slip_sys = 12)  
       character*80 cmname
c-------------------------------------------------------------------
c  Dimension other arrays used in this UMAT sub
c-------------------------------------------------------------------
       real*8
     & array1(3,3),
     & array2(3,3),
     & array3(num_slip_sys),
     & del(3,3),            ! Kronecker delta tensor
     & dir_cos_0(3,3),      ! Direction cosine of original Euler angles
     & dir_cos(3,3),        ! Direction cosine of current Euler angles
     & rel_spin(3,3),       ! relative spin at start of inc
     & rel_spin_t(3,3),     ! relative spin at end of inc
     & U_stretch(3,3), U_stretch_inv(3,3), ! Stretch tensor and its inverse
     & C0(3,3,3,3),         ! Forth order elastic tensor at crystal basis
     & C(3,3,3,3),          ! Forth order elastic tensor at labortory basis
     & F_0(3,3), F_t(3,3),  ! Deformation gradient at start and end of inc
     & F_p_0(3,3),          ! Plastic deformation gradient at start of inc
     & F_p_t(3,3),          ! Plastic deformation gradient at end of inc
     & E_el(3,3),           ! Elastic Green strain tensor (reference config)
     & F_el_0(3,3),         ! Elastic deformation gradient at start of inc
     & F_el_inv_0(3,3),     ! Inverse of last one
     & F_el_t(3,3),         ! Elastic deformation gradient at end of inc
     & F_el_inv_t(3,3),     ! Inverse of last one
     & xL_p(3,3),           ! Plastic velocity gradient tensor
     & tau(num_slip_sys),   ! Resovled shear stress on each slip system
     & rho_0(num_slip_sys), ! Dislocation density at each slip system (optional)
     & rho_t(num_slip_sys), ! Last one at end of inc
     & back_stress_one_0(num_slip_sys), ! Back stress 1, start of inc
     & back_stress_one_t(num_slip_sys), ! Back stress 1, end of inc
     & back_stress_two_0(num_slip_sys), ! Back stress 2, start of inc
     & back_stress_two_t(num_slip_sys), ! Back stress 2, end of inc
     & threshold_0(num_slip_sys),       ! Threshold resistance, start of inc
     & threshold_t(num_slip_sys),       ! Threshold resistance, end of inc
     & gamma_dot_0(num_slip_sys),       ! Shear rate, start of inc
     & gamma_dot_t(num_slip_sys),       ! Shear rate, end of inc
     & psi_t(3),                        ! Euler angles
     & spk2(3,3),                       ! Second Piola-Kirchoff stress (sym and ref config)
     & sig(3,3), sig_star(3,3),         ! Cauchy stress in lab basis and corotational basis
     & xs0(3,num_slip_sys),             ! Slip direction in lab basis before elastic deformation
     & xs0_xtal(3,num_slip_sys),        ! Slip direction in crystal basis
     & xs(3,num_slip_sys),              ! Slip direction in lab basis after elastic deformation
     & xm0(3,num_slip_sys),             ! Slip plane in lab basis before elastic deformation
     & xm0_xtal(3,num_slip_sys),        ! Slip plane in crystal basis
     & xm(3,num_slip_sys),              ! Slip plane in lab basis after elastic deformation
     & Aii(num_slip_sys,num_slip_sys),  ! Dislocation forest hardening coeff (also called latent hardening)
     & Tstarn(3,3),                     ! The SPK2 of the previous converged step
     & sigma(3,3),                      ! UNROTATED STRESS FROM NR
     & Tstarn1(3,3),                    ! SPK2 at end of incr from NR



     & MYalpha0(3),                     ! FOR FEFP ISOTROPIC
     & MYb0(6),                          ! FOR FEFP ISOTROPIC
     & MYalpha_t(3),                    ! FOR FEFP ISOTROPIC
     & MYb_t(6)                         ! FOR FEFP ISOTROPIC


       real*8 C11, C12, C44, shear_mod_0, ! Elastic moduli
     & psi_ang, theta_ang, phi_ang,
     & g0, am, s0, h0, s_sat, ah, A00, A01,
     & dtime, PI, one, plastic_work_inc, dPEEQ,
     & MYep0,MYep_t

       PI = 4.D0*DATAN(1.D0)
       one = 1.D0
       dtime = dt                       ! Timestep
c====================================================================
c      TOTAL ISVs:
c====================================================================
c      3  - Euler angles
c      9  - relative Spin Matrix
c      9  - F_p(i,j)
c      12 - dummy variables for 12 slip systems
c      12 - back_stress(12) for 12 slip systems
c      12 - threshold(12) for 12 slip systems
c      12 - gamma_dot(12) for 12 slip systems
c====================================================================

C       write(*,*) "Material Properties"
    
c====================================================================
c       Assign props() array to logical variable names
c====================================================================
c-------------------- Macroscopic Properties  -----------------------
       C11          = props(1)  ! Elastic constants C11
       C12          = props(2)  ! Elastic constants C12
       C44          = props(3)  ! Elastic constants C44, shear modulus
       psi_ang      = props(4)  ! Euler angles
       theta_ang    = props(5)
       phi_ang      = props(6)
c-------------------- Rate-dependent flow rule ----------------------       
       g0           = props(7)  ! Reference shear rate
       am           = props(8)  ! Strain rate sensitivity
       s0           = props(9) ! Initial slip resistance
c-------------------- Hardening -------------------------------------
       h0           = props(10) ! Initial hardening rate
       s_sat        = props(11) ! Saturated slip resistance
       ah           = props(12) ! Hardening exponent 
c-------------------- Threshold Stress Evolution --------------------       
       A00          = props(13) ! Dislocation self interaction coeff
       A01          = props(14) ! Dislocation interaction coeff
c-------------------- Backstress Evolution --------------------------
       C_back_one   = props(15) ! Backstress 1 generation parameter
       C_dyn_one    = props(16) ! Backstress 1 dynamic recovery para
       C_back_two   = props(17) ! Backstress 2 generation parameter
       C_dyn_two    = props(18) ! Backstress 2 dynamic recovery para


c------------ Euler angles for single xtal simulation ---------------
       psi_t(1) = psi_ang*PI/180.
       psi_t(2) = theta_ang*PI/180.
       psi_t(3) = phi_ang*PI/180.

c--------------------- Disl interaction coeff matrix ----------------
       do i = 1,num_slip_sys
         do j = 1,num_slip_sys
           Aii(i,j) = A01
         end do
         Aii(i,i) = A00
       end do
C-----NEW MY HARDENING MATRIX---------------------------------------
      Aii = A01
      do i=1,10,3
        do j=1,3
          do k=1,3
          Aii(i-1+j,i-1+k)= A00
          enddo
        enddo
      enddo
C====================================================================
C====================================================================
C
C
C     Abaqus Explicit sends in data in blocks of NBLOCK=128
C     elements at a time. 
C
C====================================================================       
C==================================================================== 
C====================================================================       
C      Start loop over Nblock       
C====================================================================
       do km = 1,nblock
c====================================================================       
c      Initialize internal state variables for the first time step
c====================================================================

         if (totalTime.le.dt.or.dt.eq.one) then
c           write(*,*) "Initializing ISVs, first time step"
c--------------- Read in Euler angles from external file ------------
c--- Important!: comment this section for poly xtal simulations -----
c--- the Euler angles will be read from file 'aeuler' through VUSDFLD
           psi_t(1) = psi_ang*PI/180.0
           psi_t(2) = theta_ang*PI/180.0
           psi_t(3) = phi_ang*PI/180.0
c--------------------- Initialize F_p and F_p_inv. ------------------
           do i = 1,3
             do j = 1,3
               F_p_0(i,j) = 0.D0
               F_el_0(i,j) = 0.D0
               rel_spin(i,j) = 0.D0
             end do
             F_p_0(i,i) = 1.D0
             F_el_0(i,i) = 1.D0
             rel_spin(i,i) = 1.D0
           end do
c------------ Initialize shear rate and back stress -----------------
           do i = 1,num_slip_sys
             gamma_dot_0(i) = 0.D0
             back_stress_one_0(i) = 0.D0
             back_stress_two_0(i) = 0.D0
           end do
c-------------------- Initialize threshold stress --------------------
           do i = 1,num_slip_sys
             threshold_0(i) = s0
           end do


           do i = 1,3
            do j = 1,3
              Tstarn(i,j) = 0.D0
            end do
          end do


c---Initialize the newly introduced elastic plastic VonMises Stuff---
c---Note this loop is true initialization, that is before start of analysis
c---You have to add the same code in next loop where you get the RHS from 
c---actual history throughout the analysis


        ! Initial backstress in Principal components
         MYalpha0(1) = 0.0
         MYalpha0(2) = 0.0
         MYalpha0(3) = 0.0
         
        ! Initial equivalent plastic strain  (scalar)
         MYep0 = 0.0

        ! Initial FeFe' , This is our history (Symmetric Tensor)
         MYb0(1) = 1.0
         MYb0(2) = 1.0
         MYb0(3) = 1.0
         MYb0(4) = 0.0
         MYb0(5) = 0.0
         MYb0(6) = 0.0





C           write(*,*) "Initialization finished!"
         end if
c====================================================================         
c       End of initialization. 
c       Read in internal state variables for nonzero time step
c====================================================================
         if (totalTime.gt.dt.and.dt.ne.one) then
c           write(*,*) "Read in ISVs, nonzero time step"
           n = 0
c-------------------- Read in Euler Angles 1-3 ----------------------
           do i = 1,3
             n = n + 1
             psi_t(i) = stateOld(km,n) 
           end do 
c-------------------- Read in Relative Spin Matrix 4-12--------------
           do i = 1,3
             do j = 1,3
               n = n + 1
               rel_spin(i,j) = stateOld(km,n)
             end do
           end do 
c-------------------- Read in F_p 13-21 -----------------------------
           do i = 1,3
             do j = 1,3
               n = n + 1
               F_p_0(i,j) = stateOld(km,n)
             end do
           end do
c-------------------- Read in dislocation shear rate 22-33 ----------
           do i = 1, num_slip_sys
             n = n + 1
             gamma_dot_0(i) = stateOld(km,n)
           end  do
c-------------------- Read in accumlated shear 34-45 ----------------
           do i = 1, num_slip_sys
             n = n + 1
             rho_0(i) = stateOld(km,n)
           end do
c-------------------- Read in threshold stress 46-57 ----------------
           do i = 1, num_slip_sys
             n = n + 1
             threshold_0(i) = stateOld(km,n)
           end do
c-------------------- Read in back stress one 58-69 -----------------
           do i = 1, num_slip_sys
             n = n + 1
             back_stress_one_0(i) = stateOld(km,n)
           end do
c-------------------- Read in back stress two 70-81 -----------------
           do i = 1, num_slip_sys
             n = n + 1
             back_stress_two_0(i) = stateOld(km,n)
           end do
c--------------------82 and 83 are For energy---------------------
c--------------------SKIP THOSE 2---------------------
            n = n + 2

                     
c-------------------- Read in Tstarn two 84-92 -----------------
           do i = 1,3
             do j = 1,3
               n = n + 1
               Tstarn(i,j) = stateOld(km,n)
             end do
           end do

c----------History for FeFp Isotropic Model----------------------
c-------Here you have to take them from true history------------

        ! Initial backstress in Principal components
           n = n+1
           MYalpha0(1) = stateOld(km,n)
           n = n+1
           MYalpha0(2) = stateOld(km,n)
           n = n+1
           MYalpha0(3) = stateOld(km,n)

           ! n = 95 here
           
          ! Initial equivalent plastic strain  (scalar)
           n = n+1
           MYep0 = stateOld(km,n)
  
          ! Initial FeFe' , This is our history (Symmetric Tensor)
           n = n+1
           MYb0(1) = stateOld(km,n)
           n = n+1
           MYb0(2) = stateOld(km,n)
           n = n+1
           MYb0(3) = stateOld(km,n)
           n = n+1
           MYb0(4) = stateOld(km,n)
           n = n+1
           MYb0(5) = stateOld(km,n)
           n = n+1
           MYb0(6) = stateOld(km,n)

           ! n = 102 here

C           write(*,*) "ISVs read in finished!"

         end if
c====================================================================         
c        End of ISVs read in. 
c====================================================================

c====================================================================       
c       Define Dir_cos and Slip System
c====================================================================
C         write(*,*) "Define Dir_cos and Slip system!"
         call calc_Dir_Cos(psi_t, dir_cos_0)
         call aa_dot_bb(3, dir_cos_0, rel_spin, dir_cos)
C		 Define slip systems for FCC materials
C        Tricks: xs and xm can be swapped for BCC materials
         call def_Slip_Sys(xm0_xtal, xs0_xtal, num_slip_sys)       

C        Rotate the slip direction and plane to the lab basis
         do n = 1, num_slip_sys
           do i = 1,3
             xs0(i,n) = 0.D0
             xm0(i,n) = 0.D0
             do j = 1,3
               xs0(i,n) = xs0(i,n) + dir_cos_0(i,j)*xs0_xtal(j,n)
               xm0(i,n) = xm0(i,n) + dir_cos_0(i,j)*xm0_xtal(j,n)
             end do
           end do
         end do

c====================================================================       
c       Define Kron and Elastic Tensor
c====================================================================
C         write(*,*) "Define Kron and Elastic Tensor!"
         call def_Kron_Del(del)
         call calc_4th_C(C11, C12, C44, del, C0)
c====================================================================       
c       Read in deformation gradient tensor
c====================================================================
C         write(*,*) "Read in deformation gradient tensor!"
         if (nshr.eq.3) then
C        3D problem
           F_0(1,1) = defgradOld(km,1)
           F_0(2,2) = defgradOld(km,2)
           F_0(3,3) = defgradOld(km,3)
           F_0(1,2) = defgradOld(km,4)
           F_0(2,3) = defgradOld(km,5)
           F_0(3,1) = defgradOld(km,6)
           F_0(2,1) = defgradOld(km,7)
           F_0(3,2) = defgradOld(km,8)
           F_0(1,3) = defgradOld(km,9)


           F_t(1,1) = defgradNew(km,1)
           F_t(2,2) = defgradNew(km,2)
           F_t(3,3) = defgradNew(km,3)
           F_t(1,2) = defgradNew(km,4)
           F_t(2,3) = defgradNew(km,5)
           F_t(3,1) = defgradNew(km,6)
           F_t(2,1) = defgradNew(km,7)
           F_t(3,2) = defgradNew(km,8)
           F_t(1,3) = defgradNew(km,9)
         elseif (nshr.eq.1) then
c        Plane Strain problem
           F_0(1,1) = defgradOld(km,1)
           F_0(2,2) = defgradOld(km,2)
           F_0(3,3) = defgradOld(km,3)
           F_0(1,2) = defgradOld(km,4)
           F_0(2,3) = 0.D0
           F_0(3,1) = 0.D0
           F_0(2,1) = defgradOld(km,5)
           F_0(3,2) = 0.D0
           F_0(1,3) = 0.D0


           F_t(1,1) = defgradNew(km,1)
           F_t(2,2) = defgradNew(km,2)
           F_t(3,3) = defgradNew(km,3)
           F_t(1,2) = defgradNew(km,4)
           F_t(2,3) = 0.D0
           F_t(3,1) = 0.D0
           F_t(2,1) = defgradNew(km,5)
           F_t(3,2) = 0.D0
           F_t(1,3) = 0.D0
         endif
c====================================================================       
c       Rotate elastic tensor and slip direction and normal direction
c====================================================================
C         write(*,*) "Rotate Elastic tensor and slip system!"
         call rotate_4th(dir_cos_0, C0, C)
         call calc_F_el(F_p_0, F_0, F_el_inv_0, F_el_0)
C         call calc_Rot_Slip(xs0, xs, F_el_0, num_slip_sys)
C         call calc_Rot_Norm(xm0, xm, F_el_inv_0, num_slip_sys)

c==================================================================== 
c        Update the rotation matrix
c====================================================================
c         write(*,*) "Updating the rotation matrix", F_p_0, F_p_t
         if (nshr.eq.3) then
c        3D problem
           U_stretch(1,1) = stretchNew(km,1)
           U_stretch(2,2) = stretchNew(km,2)
           U_stretch(3,3) = stretchNew(km,3)
           U_stretch(1,2) = stretchNew(km,4)
           U_stretch(2,3) = stretchNew(km,5)
           U_stretch(3,1) = stretchNew(km,6)
           U_stretch(3,2) = U_stretch(2,3)
           U_stretch(1,3) = U_stretch(3,1)
           U_stretch(2,1) = U_stretch(1,2)
         elseif (nshr.eq.1) then
c        Plane Strain problem
           U_stretch(1,1) = stretchNew(km,1)
           U_stretch(2,2) = stretchNew(km,2)
           U_stretch(3,3) = stretchNew(km,3)
           U_stretch(1,2) = stretchNew(km,4)
           U_stretch(2,3) = 0.D0
           U_stretch(3,1) = 0.D0
           U_stretch(3,2) = U_stretch(2,3)
           U_stretch(1,3) = U_stretch(3,1)
           U_stretch(2,1) = U_stretch(1,2)
         endif
         call inverse_3x3(U_stretch, U_stretch_inv)
         call aa_dot_bb(3, F_t, U_stretch_inv, rel_spin_t)

c================= IMPLICIT ALGORITHM =========================  

      if (.TRUE.) then        ! IMPLICIT/EXPLICIT else

        call IMPLICITUPDATEISO(F_0,F_t,F_p_0,xs0,xm0,
     &   dtime,gamma_dot_0,
     &   threshold_0,Tstarn,C0,props,
     &  sigma,
     & threshold_t,Tstarn1,F_p_t,gamma_dot_t,
     & MYb0, MYalpha0,MYep0,
     & MYb_t, MYalpha_t,MYep_t)

C  21	    FORMAT(E18.6)
C	        do i=1,3
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no') sigma(i,j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)

C       call IMPLICITUPDATE(F_0,F_t,F_p_0,xs0,xm0,
C     &  dtime,gamma_dot_0,
C     &  threshold_0,Tstarn,C0,props,
C     &  sigma,
C     &  threshold_t,Tstarn1,F_p_t,gamma_dot_t) 

       spk2 = Tstarn1
       sig = sigma
       call calc_Tau(num_slip_sys, tau, spk2, xs0, xm0)

        else                   ! IMPLICIT/EXPLICIT else
c====================================================================       
c        Calculate the plastic Velocity Gradient, Green Strain, 
C        SPK2 stress and Cauchy Stress
c        See 'Equation.pdf'
c====================================================================
C         write(*,*) "Calculate the L_p, E_el, Spk2, Sig"
         call calc_L_p(num_slip_sys, gamma_dot_0, xs0, xm0, xL_p)
         call calc_F_p_subend(xL_p, dtime, F_p_0, F_p_t)
         call calc_F_el(F_p_t, F_t, F_el_inv_t, F_el_t)
         call calc_E_el(F_el_t, E_el)
         call calc_Spk2(C, E_el, spk2)
         call calc_Sig(F_el_t, spk2, sig)
         call calc_Tau(num_slip_sys, tau, spk2, xs0, xm0)



c====================================================================       
c        Calculate the evolution of internal state variables
c====================================================================

C         write(*,*) "Evolution of internal state variables"
         call calc_back(num_slip_sys, C_back_one, C_dyn_one, 
     &   gamma_dot_0, back_stress_one_0, dtime, back_stress_one_t)
         call calc_back(num_slip_sys, C_back_two, C_dyn_two, 
     &   gamma_dot_0, back_stress_two_0, dtime, back_stress_two_t)
C         write(*,*) "Evolution of back stress: ", back_stress_t
         call calc_threshold(num_slip_sys, Aii, h0, threshold_0, 
     &   s_sat, ah, gamma_dot_0, dtime, threshold_t)
c         write(*,*) "Evolution of threshold stress: ", threshold_t
         call f(num_slip_sys, g0, tau, back_stress_one_t, 
     &   back_stress_two_t, threshold_t, am, gamma_dot_t)
C         write(*,*) "Evolution of gamma_dot: ", gamma_dot_t



        endif      ! IMPLICIT EXPLICIT IF ENDS HERE

c==================================================================== 
c        Update the stress tensor in corotational basis system
c        sig_star = R^T * sig * R, Eq. (8)
c====================================================================
         call aa_dot_bb(3, sig, rel_spin_t, array1)
         call transpose(3, rel_spin_t, array2)
         call aa_dot_bb(3, array2, array1, sig_star)
         do i = 1,ndir
           stressNew(km,i) = sig_star(i,i)
         end do
         stressNew(km,4) = sig_star(1,2)
         stressNew(km,5) = sig_star(2,3)
         stressNew(km,6) = sig_star(3,1)

c==================================================================== 
c        Update the internal energy
c        dE = sig * de / density
c====================================================================
C         write(*,*) "Update the internal energy"
         enerInternNew(km) = enerInternOld(km)
         do i = 1, ndir+nshr
           enerInternNew(km) = enerInternNew(km) + 
     &     0.5*(stressOld(km,i)+stressNew(km,i))
     &     *strainInc(km,i)/density(km)
           if(i.gt.ndir) then
             enerInternNew(km) = enerInternNew(km) + 
     &       0.5*(stressOld(km,i)+stressNew(km,i))
     &       *strainInc(km,i)/density(km)
           end if
         end do

         plastic_work_inc = 0.D0
         do i = 1, num_slip_sys
           plastic_work_inc = plastic_work_inc +
     &       DABS(tau(i)*gamma_dot_t(i)*dtime)
         end do
         enerInelasNew(km) = enerInelasOld(km) + 
     &                       plastic_work_inc/density(km)

         call calc_dPEEQ(sig, plastic_work_inc, dPEEQ)


c=====================================================================    
c        Store in internal state variables for nonzero time step
c=====================================================================
!         write(*,*) "Store in state variables "

         n = 0
c-------------------- Store in Euler Angles 1-3 ----------------------
         do i = 1,3
           n = n + 1
           stateNew(km,n) = psi_t(i)
         end do 
c-------------------- Store in Relative Spin Matrix 4-12---------------
         do i = 1,3
           do j = 1,3
             n = n + 1
             stateNew(km,n) = rel_spin_t(i,j)
           end do
         end do 
c-------------------- Store in F_p 13-21 -----------------------------
         do i = 1,3
           do j = 1,3
             n = n + 1
             stateNew(km,n) = F_p_t(i,j) 
           end do
         end do
c-------------------- Store in dislocation shear rate 22-33 ----------
         do i = 1, num_slip_sys
           n = n + 1
           stateNew(km,n) = gamma_dot_t(i)
         end  do
c-------------------- Store in accumlated shear34-45 -----------------
         do i = 1, num_slip_sys
           n = n + 1
           stateNew(km,n) = stateOld(km,n)+DABS(gamma_dot_t(i))*dtime
         end do
c-------------------- Store in threshold stress 46-57 ----------------
         do i = 1, num_slip_sys
           n = n + 1
           stateNew(km,n) = threshold_t(i)
         end do
c-------------------- Store in back stress one 58-69 -----------------
         do i = 1, num_slip_sys
           n = n + 1
           stateNew(km,n) = back_stress_one_t(i)
         end do
c-------------------- Store in back stress two 70-81 -----------------
         do i = 1, num_slip_sys
           n = n + 1
           stateNew(km,n) = back_stress_two_t(i)
         end do
c-------------------- Store in PEEQ 82 -------------------------------
         n = n + 1
         stateNew(km,n) = stateOld(km,n) + dPEEQ
c-------------------- Store in plastic disspation 83------------------
         n = n + 1
         stateNew(km,n) = enerInelasNew(km)


c-------------------- Store in Tstarn 84 to 92------------------
         do i = 1,3
           do j = 1,3
             n = n + 1
             stateNew(km,n) = spk2(i,j) 
           end do
         end do
c         write(*,*) "Next Element!"
c         write(*,*) "Next Element!"


         ! n = 92 here

             n = n + 1
             stateNew(km,n) = MYalpha_t(1)
             n = n + 1
             stateNew(km,n) = MYalpha_t(2)
             n = n + 1
             stateNew(km,n) = MYalpha_t(3)

             n = n + 1
             stateNew(km,n) = MYep_t

         ! n = 96 here

             n = n + 1
             stateNew(km,n) = MYb_t(1)
             n = n + 1
             stateNew(km,n) = MYb_t(2)
             n = n + 1
             stateNew(km,n) = MYb_t(3)
             n = n + 1
             stateNew(km,n) = MYb_t(4)
             n = n + 1
             stateNew(km,n) = MYb_t(5)
             n = n + 1
             stateNew(km,n) = MYb_t(6)

         ! n = 102 here


       
       end do 
     
       return
       end 

c=====================================================================
c=====================================================================
c      SUBROUTINE:  
c      Calculate the function f = [shear rate expression]
c      Eq. (11)
c=====================================================================
c=====================================================================	
       subroutine f(num_slip_sys, g0, tau, B1, B2, S, am, gamma_dot)
       implicit double precision (a-h,o-z,k)
       real*8 tau(num_slip_sys), B1(num_slip_sys), B2(num_slip_sys),
     & S(num_slip_sys), gamma_dot(num_slip_sys)


       do i = 1,num_slip_sys
         tau_eff = DABS(tau(i)-B1(i)-B2(i))
         sgn = SIGN(1.D0, tau(i)-B1(i)-B2(i))
         gamma_dot(i) = sgn*g0*((tau_eff/S(i))**(1.D0/am))
         if (isnan(gamma_dot(i))) then
            write(*,*) tau(i), tau_eff, S(i), sgn, am
            write(*,*) 'gamma_dot is a NaN '
            call abort
         end if

       end do
       return

       end
      
c====================================================================
c====================================================================
c      SUBROUTINE: Calculate back stress, B
c      Eq. (9)
c====================================================================
c====================================================================	
       subroutine calc_back(num_slip_sys, k_back, k_dyn, gamma_dot, 
     & B_0, dtime, B_1)
       implicit double precision (a-h,o-z,k)
       real*8    B_0(num_slip_sys),
     &           B_1(num_slip_sys),
     &           dB_dt(num_slip_sys),
     &           gamma_dot(num_slip_sys)

       do i = 1,num_slip_sys
         dB_dt(i) = k_back*gamma_dot(i) 
     &            - k_dyn*B_0(i)*DABS(gamma_dot(i))
         B_1(i) = B_0(i) + dB_dt(i)*dtime
         if (isnan(B_1(i))) then
           write(*,*) 'B_1 is a NaN '
           call abort
         end if
       end do
       
       return

       end
c====================================================================
c====================================================================
c      SUBROUTINE: Calculate threshold stress, S
c      Eq. (14)
c====================================================================
c====================================================================	
       subroutine calc_threshold(num_slip_sys, Aii, h0, threshold_0, 
     & s_sat, ah, gamma_dot, dtime, threshold_t)
       implicit double precision (a-h,o-z,k)
       real*8    threshold_0(num_slip_sys),
     &           Aii(num_slip_sys, num_slip_sys),
     &           gamma_dot(num_slip_sys),
     &           threshold_t(num_slip_sys)
       real*8    sfrac, dS

       do i = 1,num_slip_sys
         dS = 0.D0
         do j = 1,num_slip_sys
            sgn = SIGN(1.D0, 1.D0-threshold_0(j)/s_sat)
            sfrac = DABS(1.D0-threshold_0(j)/s_sat)
            dS = dS + DABS(gamma_dot(j))*Aii(i,j)*h0*sgn*(sfrac**ah)
         end do

         threshold_t(i) = threshold_0(i) + dS*dtime
         if (threshold_t(i).lt.0.D0) then
           write(*,*) dS, h0, s_sat, ah, gamma_dot
           write(*,*) 'S is negative '
           call abort
         end if
       end do

       return

       end



c====================================================================
c====================================================================
c      SUBROUTINE: Calculate the SPK2 = C:E_el
c      Eq. (5)
c====================================================================
c====================================================================	

       subroutine calc_Spk2(C, E_el, spk2)
       implicit double precision (a-h,o-z)
       real*8 C(3,3,3,3), E_el(3,3), spk2(3,3)

       do i = 1,3
         do j = 1,3
           spk2(i,j) = 0.D0
           do k = 1,3
             do l = 1,3
               spk2(i,j) = spk2(i,j) + C(i,j,k,l)*E_el(k,l)
               if (isnan(spk2(i,j))) then
                 write(*,*) 'Spk2 is a NaN '
                 call abort
               end if
             end do
           end do 
         end do
       end do
       return

       end

c====================================================================
c====================================================================
c      SUBROUTINE: Calculate the L_p
c      Eq. (2)
c====================================================================
c====================================================================	

       subroutine calc_L_p(num_slip_sys, gamma_dot, xs, xm, xL_p)
       implicit double precision (a-h,o-z)

       real*8 xL_p(3,3), xs(3,num_slip_sys), 
     & xm(3,num_slip_sys), gamma_dot(num_slip_sys)

       do i = 1,3
         do j = 1,3
           xL_p(i,j) = 0.D0
           do m = 1,num_slip_sys
             xL_p(i,j) = xL_p(i,j) + gamma_dot(m)*xs(i,m)*xm(j,m)
             if (isnan(xL_p(i,j))) then
               write(*,*) 'xL_p is a NaN '
               call abort
             end if
           end do
         end do
       end do

       return
       end

c====================================================================
c====================================================================
c      SUBROUTINE: Calculate the F_p
c      Eq. (1)
c====================================================================
c====================================================================	

       subroutine calc_F_p_subend(xL_p,dtime,F_p0,F_p1)
       
       implicit double precision (a-h,o-z)

       real*8 xL_p(3,3),F_p0(3,3),xL_p_dot_L_p(3,3),
     & exp_L_p_dtime(3,3),F_p1(3,3),c_identity(3,3)
       real*8 temp_var, det

c--------------------------------------------------------------------
c Determine omega for calculation of: exp(xL_p*dtime)
c-------------------------------------------------------------------

       call aa_dot_dot_bb(3,xL_p,xL_p,temp_var) ! Double dot product
       
       omega = dsqrt(0.5*temp_var)*dtime   ! Used in next calculation
      
       if(omega.eq.0.D0) then
         do i = 1,3
           do j = 1,3
             F_p1(i,j) = F_p0(i,j)
           end do
         end do
         return
       end if
           
c--------------------------------------------------------------------
       
       call def_Identity(c_identity) ! Define identity matrix
       call aa_dot_bb(3,xL_p,xL_p,xL_p_dot_L_p) ! Dot product
       
       do i = 1,3
         do j = 1,3
           exp_L_p_dtime(i,j) = c_identity(i,j) + xL_p(i,j)*dtime
         end do
       end do
       call calc_Determinant(exp_L_p_dtime,temp_var)
       temp_var = 1.D0/(temp_var**(1.D0/3.D0))
       do i = 1,3
         do j = 1,3
           exp_L_p_dtime(i,j) = exp_L_p_dtime(i,j)*temp_var
         end do
       end do
       
c--------------------------------------------------------------------
c Determine F_p_n+1 = exp(xL_p*dtime) * F_p_n
c-------------------------------------------------------------------        
       
       call aa_dot_bb(3,exp_L_p_dtime,F_p0,F_p1) ! Dot product
      
       return
       end
      
c====================================================================
c====================================================================
c      SUBROUTINE: Calculate the Green Strain Tensor
c      Eq. (4)
c====================================================================
c====================================================================

       subroutine calc_E_el(F_el,E_el)
       
       implicit double precision (a-h,o-z)

       real*8 F_el(3,3), E_el(3,3), F_el_t(3,3)
      
       call transpose(3,F_el,F_el_t)      ! Transpose
       call aa_dot_bb(3,F_el_t,F_el,E_el) ! Dot tensors
     
       do i = 1,3
         E_el(i,i) = E_el(i,i) - 1.D0 ! Finish calculation
           do j = 1,3
             E_el(i,j) = 0.5D0*E_el(i,j)
           end do
       end do
            
       return
       end
      
c====================================================================
c====================================================================
c      SUBROUTINE: Calculate the elastic deformation gradient
c      Eq. (0), F=Fe*Fp
c====================================================================
c====================================================================	

       subroutine calc_F_el(F_p,F,F_el_inv,F_el)
       
       implicit double precision (a-h,o-z)
       
       real*8 F_p(3,3),F(3,3),F_el(3,3), 
     & F_el_inv(3,3),F_p_inv(3,3)
       
      call inverse_3x3(F_p,F_p_inv)       ! Perform calculations
      call aa_dot_bb(3,F,F_p_inv,F_el)
      call inverse_3x3(F_el,F_el_inv)

      return 
      end
 
       
c====================================================================
c====================================================================
c      SUBROUTINE: Calculate Cauchy Stress
c      Eq. (7)
c====================================================================
c====================================================================

       subroutine calc_Sig(F_el,spk2,sig)
       
       implicit double precision (a-h,o-z)
       
       real*8 F_el(3,3),spk2(3,3),sig(3,3), 
     & F_el_t(3,3), a1(3,3)
       
       call aa_dot_bb(3,F_el,spk2,a1)
       call transpose(3,F_el,F_el_t)
       call aa_dot_bb(3,a1,F_el_t,sig)
       
       call calc_Determinant(F_el,det)


       do i = 1,3
         do j = 1,3
           sig(i,j) = sig(i,j)/det
         end do
       end do
       
       return 
       end
c====================================================================
c====================================================================
c      SUBROUTINE: Calculate the resolved shear stress
c      Eq. (3)
c====================================================================
c====================================================================

       subroutine calc_Tau(num_slip_sys, tau, sig, xs, xm)
       
       implicit double precision (a-h,o-z)
       
       real*8 tau(num_slip_sys),sig(3,3),
     & xs(3,num_slip_sys), xm(3,num_slip_sys), dv1(3), dv2(3), dv3(3)
     
       do i = 1,num_slip_sys
         
         dv1(1) = xs(1,i)   ! Dummy vectors
         dv1(2) = xs(2,i)
         dv1(3) = xs(3,i)
         
         dv2(1) = xm(1,i)   ! Dummy vectors
         dv2(2) = xm(2,i)
         dv2(3) = xm(3,i)
         
         call a_dot_bb(dv1,sig, dv3)      ! Dot product
         call a_dot_b(dv3,dv2,tau(i))     ! Dot product
         
       end do
       
       return
       end
         
c====================================================================
c====================================================================
c      SUBROUTINE: Rotate the Norm direction
c====================================================================
c====================================================================	

       subroutine calc_Rot_Norm(xm0,xm,F_el_inv, num_slip_sys)
       
       implicit double precision (a-h,o-z)
       
       real*8 
     & xm0(3,num_slip_sys),xm(3,num_slip_sys),
     & F_el_inv(3,3), d_vec_1(3),d_vec_2(3), F_el_inv_t(3,3)
     
       call transpose(3,F_el_inv,F_el_inv_t)
       
       do i = 1, num_slip_sys
       
         d_vec_1(1) = xm0(1,i)
         d_vec_1(2) = xm0(2,i)
         d_vec_1(3) = xm0(3,i)
         
         call calc_Rot_Vec(d_vec_1,d_vec_2,F_el_inv_t)
         R2   = d_vec_2(1)*d_vec_2(1) + 
     &          d_vec_2(2)*d_vec_2(2) + 
     &          d_vec_2(3)*d_vec_2(3) 

        
         xm(1,i) = d_vec_2(1)/DSQRT(R2)
         xm(2,i) = d_vec_2(2)/DSQRT(R2)
         xm(3,i) = d_vec_2(3)/DSQRT(R2)
         
       end do
       
       return
       end
         

c====================================================================
c====================================================================
c      SUBROUTINE: Rotate the Slip direction
c====================================================================
c====================================================================	

       subroutine calc_Rot_Slip(xs0,xs,F_el, num_slip_sys)
       
       implicit double precision (a-h,o-z)
       
       real*8 
     & xs0(3,num_slip_sys),xs(3,num_slip_sys),
     & F_el(3,3), d_vec_1(3),d_vec_2(3)
       
       do i = 1, num_slip_sys
       
         d_vec_1(1) = xs0(1,i)
         d_vec_1(2) = xs0(2,i)
         d_vec_1(3) = xs0(3,i)
         
         call calc_Rot_Vec(d_vec_1,d_vec_2,F_el) ! Calculation
         R2   = d_vec_2(1)*d_vec_2(1) + 
     &          d_vec_2(2)*d_vec_2(2) + 
     &          d_vec_2(3)*d_vec_2(3) 

         xs(1,i) = d_vec_2(1)/DSQRT(R2)
         xs(2,i) = d_vec_2(2)/DSQRT(R2)
         xs(3,i) = d_vec_2(3)/DSQRT(R2)
         
       end do
       
       return
       end
         
c====================================================================
c====================================================================
c      SUBROUTINE: Subroutine Rotate a Vector
c====================================================================
c====================================================================

       subroutine calc_Rot_Vec(vector1,vector2,rotation)
       
       implicit double precision (a-h,o-z)

       real*8 vector1(3),vector2(3),rotation(3,3)
       
       do i = 1,3
         sum = 0.0
         do j = 1,3
           sum = sum + rotation(i,j)*vector1(j)
         end do
         vector2(i) = sum
       end do
       
       return
       end
 

c====================================================================
c====================================================================
c      SUBROUTINE: Definition of identity matrix
c====================================================================
c====================================================================

       subroutine def_Identity(c_Identity)

       implicit double precision (a-h,o-z)
       
       real*8 c_Identity(3,3)
       
       do i = 1,3
         do j = 1,3
          c_Identity(i,j) = 0.0
         end do
          c_Identity(i,i) = 1.0
       end do  
       
       return
       end    

 
c====================================================================
c====================================================================
c       SUBROUTINE: Define the slip systems
c====================================================================
c====================================================================	 

        subroutine def_Slip_Sys(slip_direction,
     &  perp_direction,num_slip_sys)
        implicit double precision (a-h,o-z) 
c-------------------------------------------------------------------
c  Dimension arrays 
c-------------------------------------------------------------------

        real*8
     &  slip_direction(3,num_slip_sys),   ! Miller indices of slip plane normals
     &  perp_direction(3,num_slip_sys),   ! Miller indices of slip plane directions
     &  dumb_v1(3),                       ! Dumb vector
     &  dumb_v2(3)                        ! Dumb vector
     
c-------------------------------------------------------------------
c  Assign slip system normals and slip directions for an FCC.
c-------------------------------------------------------------------

c     !   plane      dir
c     /  1, 1, 1,  0, 1,-1 /  
c     /  1, 1, 1, -1, 0, 1 /  
c     /  1, 1, 1,  1,-1, 0 /  
c     /  1,-1,-1,  0,-1, 1 /  
c     /  1,-1,-1, -1, 0,-1 /  
c     /  1,-1,-1,  1, 1, 0 /  
c     / -1,-1, 1,  0,-1,-1 /
c     / -1,-1, 1,  1, 0, 1 /
c     / -1,-1, 1, -1, 1, 0 /
c     / -1, 1,-1,  0, 1, 1 /  
c     / -1, 1,-1,  1, 0,-1 /  
c     / -1, 1,-1, -1,-1, 0 / 


        slip_direction(1,1) =  1.0
        slip_direction(2,1) =  1.0
        slip_direction(3,1) =  1.0
     
        slip_direction(1,2) =  1.0
        slip_direction(2,2) =  1.0
        slip_direction(3,2) =  1.0
        
        slip_direction(1,3) =  1.0
        slip_direction(2,3) =  1.0
        slip_direction(3,3) =  1.0
        
        slip_direction(1,4) =  1.0
        slip_direction(2,4) = -1.0
        slip_direction(3,4) = -1.0
       
        slip_direction(1,5) =  1.0
        slip_direction(2,5) = -1.0
        slip_direction(3,5) = -1.0
        
        slip_direction(1,6) =  1.0
        slip_direction(2,6) = -1.0
        slip_direction(3,6) = -1.0
        
        slip_direction(1,7) = -1.0
        slip_direction(2,7) = -1.0
        slip_direction(3,7) =  1.0

        slip_direction(1,8) = -1.0
        slip_direction(2,8) = -1.0
        slip_direction(3,8) =  1.0
        
        slip_direction(1,9) = -1.0
        slip_direction(2,9) = -1.0
        slip_direction(3,9) =  1.0
        
        slip_direction(1,10)= -1.0
        slip_direction(2,10)=  1.0
        slip_direction(3,10)= -1.0
        
        slip_direction(1,11)= -1.0
        slip_direction(2,11)=  1.0
        slip_direction(3,11)= -1.0
        
        slip_direction(1,12)= -1.0
        slip_direction(2,12)=  1.0
        slip_direction(3,12)= -1.0
      

        perp_direction(1,1) =  0.0               
        perp_direction(2,1) =  1.0
        perp_direction(3,1) = -1.0
                     
        perp_direction(1,2) = -1.0               
        perp_direction(2,2) =  0.0
        perp_direction(3,2) =  1.0              
        
        perp_direction(1,3) =  1.0
        perp_direction(2,3) = -1.0               
        perp_direction(3,3) =  0.0               
        
        perp_direction(1,4) =  0.0               
        perp_direction(2,4) = -1.0               
        perp_direction(3,4) =  1.0
        
        perp_direction(1,5) = -1.0               
        perp_direction(2,5) =  0.0               
        perp_direction(3,5) = -1.0               
        
        perp_direction(1,6) =  1.0
        perp_direction(2,6) =  1.0
        perp_direction(3,6) =  0.0               
        
        perp_direction(1,7) =  0.0               
        perp_direction(2,7) = -1.0
        perp_direction(3,7) = -1.0

        perp_direction(1,8) =  1.0
        perp_direction(2,8) =  0.0               
        perp_direction(3,8) =  1.0               
        
        perp_direction(1,9) = -1.0               
        perp_direction(2,9) =  1.0               
        perp_direction(3,9) =  0.0               
        
        perp_direction(1,10)=  0.0               
        perp_direction(2,10)=  1.0               
        perp_direction(3,10)=  1.0               
        
        perp_direction(1,11)=  1.0
        perp_direction(2,11)=  0.0               
        perp_direction(3,11)= -1.0
        
        perp_direction(1,12)= -1.0               
        perp_direction(2,12)= -1.0 
        perp_direction(3,12)=  0.0 
        
c-------------------------------------------------------------------
c  Normalize Miller Indices
c-------------------------------------------------------------------
        
        do i = 1,num_slip_sys
          dumb_v1(1) = perp_direction(1,i)
          dumb_v1(2) = perp_direction(2,i)
          dumb_v1(3) = perp_direction(3,i)
          
          dumb_v2(1) = slip_direction(1,i)
          dumb_v2(2) = slip_direction(2,i)
          dumb_v2(3) = slip_direction(3,i)
            
          call normalize_vector(dumb_v1)
          call normalize_vector(dumb_v2)
          
          perp_direction(1,i) = dumb_v1(1)
          perp_direction(2,i) = dumb_v1(2)
          perp_direction(3,i) = dumb_v1(3)
                                
          slip_direction(1,i) = dumb_v2(1)
          slip_direction(2,i) = dumb_v2(2)
          slip_direction(3,i) = dumb_v2(3)
          
        end do
        
        
c-------------------------------------------------------------------
c  Check for normality
c-------------------------------------------------------------------
        
        do i = 1,num_slip_sys
            dumb_v1(1) = perp_direction(1,i)
            dumb_v1(2) = perp_direction(2,i)
            dumb_v1(3) = perp_direction(3,i)
            
            dumb_v2(1) = slip_direction(1,i)
            dumb_v2(2) = slip_direction(2,i)
            dumb_v2(3) = slip_direction(3,i)
            
            prod = 0.0
            
            call a_dot_b(dumb_v1,dumb_v2,prod)
              
            if (prod .gt.  1E-5) then
              write(7,*) 'ERROR: slip sys not normal'
            else
C              write(*,*) 'Normal'
            end if
                          
          
        end do
                   
        return
        end
        

c====================================================================
c      Subroutine: Calculate the direction cosines 
c====================================================================
c====================================================================	 

       subroutine calc_Dir_Cos(psi,dir_cos)
       
       implicit double precision (a-h,o-z)
       
       real*8 psi(3),dir_cos(3,3)
       
       s1 = dsin(psi(1))     ! Perform calculation
       c1 = dcos(psi(1))
       s2 = dsin(psi(2))
       c2 = dcos(psi(2))
       s3 = dsin(psi(3))
       c3 = dcos(psi(3))

       dir_cos(1,1) = c1*c3 - s1*s3*c2
       dir_cos(1,2) = s1*c3 + c1*s3*c2
       dir_cos(1,3) = s3*s2

       dir_cos(2,1) = -c1*s3 - s1*c3*c2
       dir_cos(2,2) = -s1*s3 + c1*c3*c2
       dir_cos(2,3) = c3*s2

       dir_cos(3,1) = s1*s2
       dir_cos(3,2) = -c1*s2
       dir_cos(3,3) = c2
       
       return
       end     
c====================================================================
c====================================================================
c      Define the elastic tensor
c====================================================================
c====================================================================	 

       subroutine calc_4th_C(C_11, C_12, C_44,del,C)
       
       implicit double precision (a-h,o-z)
       
       real*8 del(3,3), C(3,3,3,3)
       
       do i = 1,3
        do j = 1,3
         do k = 1,3
          do l = 1,3
           C(i,j,k,l) = C_12 * del(i,j) * del(k,l) +
     &      C_44 * (del(i,k)*del(j,l)+del(i,l)*del(k,j))
          end do
         end do
        end do
       end do
       C(1,1,1,1) = C_11
       C(2,2,2,2) = C_11
       C(3,3,3,3) = C_11
       
       return 
       end
 
c====================================================================
c====================================================================
c      Calculate the Equivalent plastic strain inc
c====================================================================
c====================================================================	 

       subroutine calc_dPEEQ(sig, plastic_work_inc ,dPEEQ)
       implicit double precision (a-h,o-z)
       real*8    sig(3,3), sig_dev(3,3)
       real*8    von_Mise, hydro
       hydro = (sig(1,1)+sig(2,2)+sig(3,3))/3.D0
       sig_dev = sig
       sig_dev(1,1) = sig(1,1) - hydro
       sig_dev(2,2) = sig(2,2) - hydro
       sig_dev(3,3) = sig(3,3) - hydro
       call aa_dot_dot_bb(3, sig_dev, sig_dev, von_Mise) 
       von_Mise = DSQRT(von_Mise*1.5D0)
       dPEEQ = plastic_work_inc/von_Mise
       if (plastic_work_inc .eq. 0.D0) then
         dPEEQ = 0.D0
       end if
       return
       end


c====================================================================
c====================================================================
c====================== Utility  Subroutines ========================
c====================================================================
c====================================================================

      
c====================================================================
c====================================================================
c      SUBROUTINE: Define Kronecker Delta tensor
c====================================================================
 

       subroutine def_Kron_Del(del)

       implicit double precision (a-h,o-z)
       
       real*8 del(3,3)
       
       do i = 1,3
         do j = 1,3
          del(i,j) = 0.0
         end do
          del(i,i) = 1.0
       end do  
       
       return
       end      

c====================================================================
c====================================================================
c      SUBROUTINE: dot product between a and b
c====================================================================
c====================================================================	 

       subroutine a_dot_b(v1,v2,prod)
       
       implicit double precision (a-h,o-z)
       
       real*8 v1(3),v2(3)
       
       prod = 0.0    ! Initialize 
       
       do i = 1,3
         prod = prod + v1(i)*v2(i) ! Perform calculation
       end do
      
       return
       end

c--------------------------------------------------------------------
c  SUBROUTINE: Calculate a vector dot product.
c
c  c = a dot bb
c
c--------------------------------------------------------------------


       subroutine a_dot_bb(a,b,c)
       
       implicit double precision (a-h,o-z)
       
       real*8 a(3),b(3,3),c(3)
       
       do i = 1,3
         c(i) = 0.0  ! Initialize
         do j = 1,3
           c(i) = c(i)+a(j)*b(j,i) ! Perform calculation
         end do
       end do
       
       return
       end
        
c--------------------------------------------------------------------
c  SUBROUTINE: Calculate a vector cross product.
c
c  c = a X b
c
c--------------------------------------------------------------------

      subroutine cross_product(a1,a2,a3,b1,b2,b3,c1,c2,c3)

      implicit double precision (a-h,o-z)

      c1 = a2*b3 - a3*b2
      c2 = a3*b1 - a1*b3
      c3 = a1*b2 - a2*b1

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Calculate sin(theta) between two vectors.
c
c====================================================================
c====================================================================      

      subroutine calc_sin(x1,x2,x3,y1,y2,y3,z)

      implicit double precision (a-h,o-z)

      z = sqrt(1 - (x1*y1 + x2*y2 + x3*y3)**2)

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Normalize the length of a vector to one.
c
c--------------------------------------------------------------------

      subroutine normalize_vector(v1)

      implicit double precision (a-h,o-z)
      
      Dimension v1(3)

      xlength = sqrt(v1(1)*v1(1)+v1(2)*v1(2)+v1(3)*v1(3))
      v1(1) = v1(1) / xlength
      v1(2) = v1(2) / xlength
      v1(3) = v1(3) / xlength

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Transpose a (n x n) tensor.
c
c--------------------------------------------------------------------

      subroutine transpose(n,a,b)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), b(n,n)

      do i = 1,n
        do j = 1,n
          b(i,j) = a(j,i)
        end do
      end do

      return
      end


c====================================================================
c====================================================================
c  SUBROUTINE: 
c  Calculate the dot product of two 2nd rank tensors.
c  Result is stored in cc(i,j)
c
c--------------------------------------------------------------------

      subroutine aa_dot_bb(n,a,b,c)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), b(n,n), c(n,n)

      do i = 1,n
        do j = 1,n
          c(i,j) = 0
          do k = 1,n
            c(i,j) = c(i,j) + a(i,k)*b(k,j)
          end do
        end do
      end do

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Calculate the double dot product of two 2nd rank tensors.
c
c--------------------------------------------------------------------

      subroutine aa_dot_dot_bb(n,a,b,sum)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), b(n,n)

      sum = 0.0
      do i = 1,n
        do j = 1,n
          sum = sum + a(i,j)*b(i,j)
        end do
      end do

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Calculate the double dot product of two 4th rank tensors.
c  Result is stored in c(i,j,k,l)
c
c--------------------------------------------------------------------

      subroutine aaaa_dot_dot_bbbb(n,a,b,c)

      implicit double precision (a-h,o-z)

      real*8 a(n,n,n,n), b(n,n,n,n), c(n,n,n,n)

      do i = 1,n
       do j = 1,n
        do k = 1,n
         do l = 1,n
          c(i,j,k,l) = 0
          do m1 = 1,n
           do m2 = 1,n
            c(i,j,k,l) = c(i,j,k,l) + a(i,j,m1,m2)*b(m1,m2,k,l)
           end do !m2
          end do !m1
         end do !l
        end do !k
       end do !j
      end do !i

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Calculate the double dot product of a 4th rank tensor and
c  a 2nd rank tensor.  Result is stored in c(i,j).
c
c--------------------------------------------------------------------

      subroutine aaaa_dot_dot_bb(n,a,b,c)

      implicit double precision (a-h,o-z)

      real*8 a(n,n,n,n), b(n,n), c(n,n)

      do i = 1,n
       do j = 1,n
        c(i,j) = 0
        do k = 1,n
         do l = 1,n
          c(i,j) = c(i,j) + a(i,j,k,l)*b(k,l)
         end do !l
        end do !k
       end do !j
      end do !i

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Calculate the double dot product of a 2nd rank tensor and
c  a 4th rank tensor.  Result is stored in c(i,j).
c
c--------------------------------------------------------------------

      subroutine aa_dot_dot_bbbb(n,a,b,c)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), b(n,n,n,n), c(n,n)

      do i = 1,n
       do j = 1,n
        c(i,j) = 0
        do k = 1,n
         do l = 1,n
          c(i,j) = c(i,j) + a(k,l) * b(k,l,i,j)
         end do !l
        end do !k
       end do !j
      end do !i

      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Rotates any 3x3x3x3 tensor by a rotation matrix.
c
c  c(i,j,k,l) = a(i,m) * a(j,n) * a(k,p) * a(l,q) * b(m,n,p,q)
c
c--------------------------------------------------------------------

      subroutine rotate_4th(a,b,c)

      implicit double precision (a-h,r-z)

      real*8 a(3,3), b(3,3,3,3), c(3,3,3,3)
      do i = 1,3
        do j = 1,3
          do k = 1,3
            do l = 1,3
              c(i,j,k,l) = 0.D0
            end do
          end do
        end do
      end do

      do i = 1,3
        do j = 1,3
          do k = 1,3
            do l = 1,3
              do m = 1,3
                do n = 1,3
                  do p = 1,3
                    do q = 1,3
                      c(i,j,k,l) = c(i,j,k,l) + 
     &                a(i,m)*a(j,n)*a(k,p)*a(l,q)*b(m,n,p,q)

                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      return
      end

c====================================================================
c====================================================================
c
c  SUBROUTINE: Calculate the inverse of a 3 x 3 matrix.
c
c--------------------------------------------------------------------

      subroutine inverse_3x3(a,b)

      implicit double precision (a-h,o-z)

      real*8 a(3,3), b(3,3)

      b(1,1) = a(2,2) * a(3,3) - a(3,2) * a(2,3)
      b(1,2) = a(3,2) * a(1,3) - a(1,2) * a(3,3)
      b(1,3) = a(1,2) * a(2,3) - a(2,2) * a(1,3)
      b(2,1) = a(3,1) * a(2,3) - a(2,1) * a(3,3)
      b(2,2) = a(1,1) * a(3,3) - a(3,1) * a(1,3)
      b(2,3) = a(2,1) * a(1,3) - a(1,1) * a(2,3)
      b(3,1) = a(2,1) * a(3,2) - a(3,1) * a(2,2)
      b(3,2) = a(3,1) * a(1,2) - a(1,1) * a(3,2)
      b(3,3) = a(1,1) * a(2,2) - a(2,1) * a(1,2)

      det = a(1,1) * b(1,1) + a(1,2) * b(2,1) + a(1,3) * b(3,1)

      do i = 1,3
         do j = 1,3
            b(i,j) = b(i,j) / det
         end do
      end do

      return
      end


c====================================================================
c====================================================================
c  SUBROUTINE: 
c  Solve simultaneous equations using LU decomposition (Crout's method)
c  Result is stored in b(i)
c
c  Reference: "Numerical Recipes" Section 2.3  p. 31
c
c--------------------------------------------------------------------

      subroutine simeq(n,a,b)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), b(n), index(n)

      call LU_Decomp(n,a,index)
      call LU_BackSub(n,a,index,b)

      return
      end

c====================================================================
c====================================================================
c  SUBROUTINE: 
c  Calculate the inverse of a matrix using
c  LU decomposition (Crout's method)
c
c  Reference: "Numerical Recipes" Section 2.3  p. 31
c
c--------------------------------------------------------------------

      subroutine inverse(n,a,b)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), b(n,n), c(n,n), index(n)

      do i = 1,n
         do j = 1,n
            c(i,j) = a(i,j)
         end do
      end do

      do i = 1,n
         do j = 1,n
            b(i,j) = 0.0
         end do
         b(i,i) = 1.0
      end do

      call LU_Decomp(n,c,index)
      do j = 1,n
         call LU_BackSub(n,c,index,b(1,j))
      end do

      return
      end

c====================================================================
c====================================================================
c  SUBROUTINE: 
c  This sub performs an LU Decomposition (Crout's method) on the
c  matrix "a". It uses partial pivoting for stability. The index()
c  vector is used for the partial pivoting.  The v() vector is
c  a dummy work area.
c
c  Reference: "Numerical Recipes" Section 2.3  p. 31
c
c--------------------------------------------------------------------

      subroutine LU_Decomp(n,a,index)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), index(n), v(n)

      tiny = 1.0e-20

c--------------------------------------------------------------------
c  Loop over the rows to get the implicit scaling info.
c--------------------------------------------------------------------

      do i = 1,n
         a_max = 0.0
         do j = 1,n
            a_max = max(a_max,abs(a(i,j)))
         end do !j
         v(i) = 1.0 / a_max
      end do !i

c--------------------------------------------------------------------
c  Begin big loop over all the columns.
c--------------------------------------------------------------------

      do j = 1,n

         do i = 1,j-1
            sum = a(i,j)
            do k = 1,i-1
               sum = sum - a(i,k) * a(k,j)
            end do
            a(i,j) = sum
         end do

         a_max = 0.0
         do i = j,n
            sum = a(i,j)
            do k = 1,j-1
               sum = sum - a(i,k) * a(k,j)
            end do
            a(i,j) = sum
            dummy = v(i) * abs(sum)
            if ( dummy .gt. a_max ) then
               imax = i
               a_max = dummy
            end if
         end do

c--------------------------------------------------------------------
c  Pivot rows if necessary.
c--------------------------------------------------------------------

         if ( j .ne. imax ) then
            do k = 1,n
               dummy = a(imax,k)
               a(imax,k) = a(j,k)
               a(j,k) = dummy
            end do
            v(imax) = v(j)
         end if
         index(j) = imax

c--------------------------------------------------------------------
c  Divide by the pivot element.
c--------------------------------------------------------------------

         if ( a(j,j) .eq. 0.0 ) a(j,j) = tiny
         if ( j .ne. n ) then
            dummy = 1.0 / a(j,j)
            do i = j+1,n
               a(i,j) = a(i,j) * dummy
            end do
         end if

      end do !j

      return
      end

c====================================================================
c====================================================================
c  SUBROUTINE: 
c  Solves a set of simultaneous equations by doing back substitution.
c  The answer in returned in the b() vector.  The a(,) matrix
c  must have already been "LU Decomposed" by the above subroutine.
c
c  Reference: "Numerical Recipes" Section 2.3  p. 31
c
c--------------------------------------------------------------------

      subroutine LU_BackSub(n,a,index,b)

      implicit double precision (a-h,o-z)

      real*8 a(n,n), index(n), b(n)

      ii = 0

c--------------------------------------------------------------------
c  Do the forward substitution.
c--------------------------------------------------------------------

      do i = 1,n
         m = index(i)
         sum = b(m)
         b(m) = b(i)
         if ( ii .ne. 0 ) then
            do j = ii,i-1
               sum = sum - a(i,j) * b(j)
            end do
         else if ( sum .ne. 0.0 ) then
            ii = i
         end if
         b(i) = sum
      end do

c--------------------------------------------------------------------
c  Do the back substitution.
c--------------------------------------------------------------------

      do i = n,1,-1
         sum = b(i)
         if ( i .lt. n ) then
            do j = i+1,n
               sum = sum - a(i,j) * b(j)
            end do
         end if
         b(i) = sum / a(i,i)
      end do

      return
      end

c====================================================================
c====================================================================
c  SUBROUTINE: 
c  Restore a symmetric 4th rank tensor stored in Voigt notation
c  back to its 4th rank form.
c
c--------------------------------------------------------------------

      subroutine Voigt_to_forth(b,a)

      implicit double precision (a-h,o-z)

      real*8 a(3,3,3,3), b(6,6)

      do i = 1,3
       do j = 1,3
        ia = i
        if (i.ne.j) ia=9-i-j
        do k = 1,3
         do l = 1,3
          ib = k
          if (k.ne.l) ib=9-k-l
          a(i,j,k,l) = b(ia,ib)
          if (ia.gt.3) a(i,j,k,l) = a(i,j,k,l) / 2
          if (ib.gt.3) a(i,j,k,l) = a(i,j,k,l) / 2
         end do
        end do
       end do
      end do

      return
      end


c====================================================================
c====================================================================
c  SUBROUTINE: 
c  Store a SYMMETRIC 4th rank tensor in Voigt notation.
c
c--------------------------------------------------------------------

      subroutine forth_to_Voigt(a,b)

      implicit double precision (a-h,o-z)

      real*8 a(3,3,3,3), b(6,6)

      do i = 1,3
       do j = i,3   ! not 1 !!!
        ia = i
        if (i.ne.j) ia=9-i-j
        do k = 1,3
         do l = k,3 ! not 1 !!!
          ib = k
          if (k.ne.l) ib=9-k-l
          b(ia,ib) = a(i,j,k,l)
         end do
        end do
       end do
      end do

      return
      end



c====================================================================
c====================================================================
c  FUNCTION: 
c  Perform x**y but while retaining the sign of x.
c
c--------------------------------------------------------------------

      function power(x,y)

      implicit double precision (a-h,o-z)

      if (x.eq.0.0) then
        if (y.gt.0.0) then
          power = 0.0
        else if (y .lt. 0.0) then
          power = 1.0d+300
        else
          power = 1.0
        end if
      else
         power = y * log10(abs(x))
         if (power .gt. 300.) then
           power = 1.d+300
         else
           power = 10.d0 ** power
         end if
         if (x .lt. 0.0) power = -power
      end if

      return
      end

c===================================================================
c===================================================================
c  SUBROUTINE:
c  Print out Euler angles in Kocks notation.
c
c-------------------------------------------------------------------

      subroutine kocks_angles(angle ,array1)

      implicit double precision (a-h,o-z)

      real*8 angle(3), array1(3,3)

      pi = 4 * DATAN(1.D0)

      if (DABS(array1(3,3)) .gt. 0.99999) then
        psi   = DATAN2(array1(2,1),array1(1,1))
        theta = 0.0
        phi   = 0.0
      else
        psi   = DATAN2(array1(2,3),array1(1,3))
        theta = DACOS(array1(3,3))
        phi   = DATAN2(array1(3,2),-array1(3,1))
      end if
      angle(1) = psi
      angle(2) = theta
      angle(3) = phi
      return
      end

c====================================================================
c====================================================================
c  SUBROUTINE:
c  Calculate the determinant of a 3 x 3 matrix.
c
c--------------------------------------------------------------------

       subroutine calc_Determinant(a,det)
       
       implicit double precision (a-h,o-z)
       
       real*8 a(3,3)
       
       b1 = a(2,2) * a(3,3) - a(3,2) * a(2,3)    ! Perform calculation
       b2 = a(3,1) * a(2,3) - a(2,1) * a(3,3)
       b3 = a(2,1) * a(3,2) - a(3,1) * a(2,2)

       det = a(1,1) * b1 + a(1,2) * b2 + a(1,3) * b3

       return
       end

c====================================================================
c====================================================================
c  SUBROUTINE:NEWTON RAPHSON------------ NONLINEAR FUNCTIONS
c
c--------------------------------------------------------------------


        subroutine NEWTON_RAPHSON(
     & dt,     
     & Fg_new,     
     & Fp_old,     
     & Fp_new,
     & Fe,       
     & gdot_slip,    
     & tauc_slip_old,  
     & tauc_slip_new,  
     & Tstar_v, 
     & iconv,
     & ising,          
     & nslip,
     & prop,
     & ETANTENSOR,
     & slist,
     & mlist) 
!***********************************************************************
!***        NEWTON-RAPHSON Calculation      ***
!***********************************************************************

       implicit none

!    *** Definition of variables *** 
       integer :: iconv,ising,nslip
       DOUBLE PRECISION :: dt,Fg_new,Fp_old,Fp_new,
     &      Sslip,slist,mlist,
     &      tauc_slip_old,tauc_slip_new,Sslip_v,
     &      Tstar_v,dgmaxc,
     &      prop,ETANTENSOR,Cslip_66
       integer:: i,j,k,iouter,iinner    
       DOUBLE PRECISION:: invFp_old,det,A,Estar0_v,Tstar0_v,
     &      mm,mm1,vv,Dslip,
     &      tau_slip,gdot_slip,
     &      R1,norm1,
     &      Jacobi,invJacobi,dTstar_v,R2,
     &      dtauc_slip,norm2,dLp,
     &      Estar,Estar_v,invFp_new,
     &      Lp,Fe,
     &      dgdot_dtaucslip
       DOUBLE PRECISION:: I3,cons1,crite,tol_in,tol_out,CPFE_det,
     & sigma_v  


       DIMENSION Fg_new(3,3),Fp_old(3,3),Fp_new(3,3),
     &      Sslip(12,3,3),slist(12,3),mlist(12,3),
     &      tauc_slip_old(12),tauc_slip_new(12),Sslip_v(12,6),
     &      Tstar_v(6),
     &      prop(23),ETANTENSOR(3,3,3,3),Cslip_66(6,6)    
      DIMENSION invFp_old(3,3),A(3,3),Estar0_v(6),Tstar0_v(6),
     &      mm(3,3),mm1(3,3),vv(6),Dslip(6,12),
     &      tau_slip(12),gdot_slip(12),
     &      R1(6),
     &      Jacobi(6,6),invJacobi(6,6),dTstar_v(6),R2(12),
     &      dtauc_slip(12),dLp(3,3),
     &      Estar(3,3),Estar_v(6),invFp_new(3,3),
     &      Lp(3,3),Fe(3,3),
     &      dgdot_dtaucslip(12),I3(3,3),sigma_v(6)

!    *** Numerical parameters ***
      integer, parameter :: nouter=50
      DOUBLE PRECISION, parameter :: tol_outer=1.0e-3
      integer, parameter :: ninner=5000
      DOUBLE PRECISION, parameter :: tol_inner=1.0e-4   
      DOUBLE PRECISION, parameter :: eta = 8.D0 
      integer, parameter :: numerical=0
      DOUBLE PRECISION, parameter :: pert_nr=1.0e-8 
      

      crite=eta*16.D0/nslip

!    *** Tolerences ***
      tol_in=tol_inner*16.D0
      tol_out=tol_outer*16.D0 

!    *** Error treatment ***
       dgmaxc=0
       iconv=0
       ising=0

!    *** Calculation of Fp_old(-1) ***
!      invFp_old=Fp_old   
      call inverse2(Fp_old,invFp_old,3)
      CALL DETERMINANTSOT(det,Fp_old)
!      call invert(invFp_old,3,0,0,det,3)
      if (det==0.0D0) then
         ising=1
         return
      endif


      I3 = 0.D0

      DO i = 1,3
        I3(i,i) = 1.D0
      END DO

      ! GET SCHMID STUFF FIRST
      call constitutive_calc_SchmidM(slist,mlist,nslip,Sslip,Sslip_v) 
            

!    *** Calculation of A and T*0 (see Kalidindi) ***
       A = 0.D0
       A=matmul(transpose(matmul(Fg_new,invFp_old)),
     &    matmul(Fg_new,invFp_old))
       Estar0_v = 0.D0
       call CPFE_33to6((A-I3)/2,Estar0_v)
       CALL CPFE_3333to66(ETANTENSOR,Cslip_66)
      Tstar0_v=matmul(Cslip_66,Estar0_v)

!    *** Calculation of Dslip (see Kalidindi) *** 
          Dslip = 0.D0
        do i=1,nslip
            mm=matmul(A,Sslip(i,:,:))
            mm1=(mm+transpose(mm))/2
            call CPFE_33to6(mm1,vv)
            Dslip(:,i)=matmul(Cslip_66,vv)
        enddo


        ! IMPORTANT TO START OF THE COMPUTATION
        tauc_slip_new = tauc_slip_old

!    *** Second level of iterative procedure: Resistences ***
      do iouter=1,nouter
!    *** First level of iterative procedure: Stresses ***
      do iinner=1,ninner

!    *** Calculation of gdot_slip ***    
        do i=1,nslip
            CALL DOTPROD(cons1,Tstar_v,Sslip_v(i,:),6)
            tau_slip(i) = cons1
        enddo


        call slip_rate(tau_slip,tauc_slip_new,gdot_slip,
     &     dgdot_dtaucslip)

     
C============HERE=====YOU========ARE===================
!    *** Evaluation of Tstar and Gn (see Kalidindi) ***
        vv=0
        do i=1,nslip
            vv=vv-gdot_slip(i)*Dslip(:,i)
        enddo
        R1=Tstar_v-Tstar0_v-vv*dt  
        norm1=maxval(abs(R1))  
        if (norm1.LT.tol_in) then 
            goto 100
        endif
 
C            WRITE(*,*) 'INSIDE INNER LOOP'
C  21	    FORMAT(E18.6)
C	        do i=1,6
C              do j=1,1
C                WRITE(*, FMT=21 ,advance = 'no') Tstar_v(i)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)   
C         WRITE(*,*) 'INNER TRIAL NO'     
C         WRITE(*,*)     iinner-1  



!    *** Jacobi Calculation ***
        if (numerical==1) then
!    *** Perturbation method ***
        else
!    *** Analytical Calculation ***
        Jacobi=0
        do i=1,nslip
            do j=1,6
            do k=1,6
        Jacobi(j,k)=Jacobi(j,k)
     &     +Dslip(j,i)*Sslip_v(i,k)*dgdot_dtaucslip(i)
            enddo
            enddo
        enddo
        Jacobi=Jacobi*dt
        do i=1,6
            Jacobi(i,i)=1.0D0 +Jacobi(i,i)
        enddo
        endif
!    *** End of the Jacobi calculation ***

!    *** Inversion of the Jacobi matrix ***
        call inverse2(Jacobi,invJacobi,6)

        call DETMYABC(Jacobi,det)

C        invJacobi=Jacobi
C        call invert(invJacobi,6,0,0,det,6)

        if (det==0.0D0) then
            do i=1,6
        Jacobi(i,i)=1.05d0*maxval(Jacobi(i,:))
            enddo
            invJacobi=Jacobi
            call inverse2(Jacobi,invJacobi,6)
           ! call invert(invJacobi,6,0,0,det,6)
            if (det==0.0D0) then
        ising=1
        return
            endif
        endif



        dTstar_v=matmul(invJacobi,R1)

!    *** Correction (see Kalidindi) ***
        do i=1,6
            if (abs(dTstar_v(i)).GT.crite) then   ! THIS IS THAT 2/3 tcr
        dTstar_v(i)=sign(crite,dTstar_v(i))
            endif
        enddo
        Tstar_v=Tstar_v-dTstar_v

        enddo     ! INNER LOOP ENDS HERE &
                  ! THE LOOP WILL JUMP TO 100 IN CASE OF CONVERGENCE

        iconv=1
        return     ! THIS RETURN IS FAILSAFE FOR EXCEEDING INNER NO OF MAX. ITERATIONS
!    *** End of the first level of iterative procedure ***

 100   continue
 


C       WRITE(*,*) 'OUTSIDE INNER LOOP INSIDE OUTER=========='
C       WRITE(*,*) 'OUTSIDE INNER LOOP INSIDE OUTER=========='
        call hardening(tauc_slip_new,gdot_slip,dtauc_slip)

!    *** Arrays of residuals ***
        R2=tauc_slip_new-tauc_slip_old-dtauc_slip*dt 
        norm2=maxval(abs(R2))
        if (norm2.LT.tol_out) then
           tauc_slip_new=tauc_slip_old+dtauc_slip*dt  ! DONT FORGET TO UPDATE BEFORE LEAVING
           goto 200
        endif
        tauc_slip_new=tauc_slip_old+dtauc_slip*dt


        enddo     ! OUTER LOOP ENDS HERE  &
                  ! THE LOOP WILL JUMP TO 200 IN CASE OF CONVERGENCE


        iconv=2
        return    ! THIS RETURN IS FAILSAFE FOR EXCEEDING OUTER ITERATIONS


!    *** End of the second level of iterative procedure ***

 200   continue

 
        call plastic_vel_grad(dt,Sslip,tau_slip,tauc_slip_new,Lp)
 
!    *** Calculation of Fp(t+dt) (see Kalidindi) ***
        dLp=I3+Lp*dt
        Fp_new=matmul(dLp,Fp_old)
        det =  CPFE_det(Fp_new)
        Fp_new=Fp_new/det**(1.0D0/3.0D0)
     
C          WRITE(*,*)  'BELOW IS RM2'
C  25	    FORMAT(E18.6)
C	        do i=1,3
C              do j=1,3
C                WRITE(*, FMT=25 ,advance = 'no') Lp(i,j) !Lp(i)  tauc_slip_new(i)
C              end do
C                WRITE(*,*) 
C          end do 

!    *** Calculation of F*(t+dt) (see Kalidindi) ***
!        invFp_new=Fp_new
!        call invert(invFp_new,3,0,0,det,3)
        CALL inverse2(Fp_new,invFp_new,3)
        CALL DETERMINANTSOT(det,Fp_new)
        if (det==0.0) then
            ising=1
            return
        endif
        Fe=matmul(Fg_new,invFp_new)

!    *** Calculation of Estar ***
        Estar=0.5D0*(matmul(transpose(Fe),Fe)-I3)
        call CPFE_33to6(Estar,Estar_v)

!    *** Calculation of the Cauchy stress ***
!    *** Calculation of the Cauchy stress ***

        call CPFEM_Cauchy(Estar_v,Fe,Cslip_66,sigma_v)




        
      return
      end  Subroutine NEWTON_RAPHSON



          !!!!!!!!!!!!!!!!!!!! SUBROUTINE STARTS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      SUBROUTINE inverse2(M,c,n)
          !============================================================
          ! Inverse matrix
          ! Method: Based on Doolittle LU factorization for Ax=b
          ! Alex G. December 2009
          !-----------------------------------------------------------
          ! input ...
          ! a(n,n) - array of coefficients for matrix A
          ! n      - dimension
          ! output ...
          ! c(n,n) - inverse matrix of A
          ! comments ...
          ! the original matrix a(n,n) will be destroyed 
          ! during the calculation
          !===========================================================
          implicit none 
          integer n
          double precision a(n,n), c(n,n),M(n,n)
          double precision L(n,n), U(n,n), b(n), d(n), x(n)
          double precision coeff
          integer i, j, k
  
          ! step 0: initialization for matrices L and U and b
          ! Fortran 90/95 aloows such operations on matrices
          a = M
          L=0.0
          U=0.0
          b=0.0
  
          ! step 1: forward elimination
          do k=1, n-1
            do i=k+1,n
                coeff=a(i,k)/a(k,k)
                L(i,k) = coeff
                do j=k+1,n
                  a(i,j) = a(i,j)-coeff*a(k,j)
                end do
            end do
          end do
  
          ! Step 2: prepare L and U matrices 
          ! L matrix is a matrix of the elimination coefficient
          ! + the diagonal elements are 1.0
          do i=1,n
            L(i,i) = 1.0
          end do
          ! U matrix is the upper triangular part of A
          do j=1,n
            do i=1,j
              U(i,j) = a(i,j)
            end do
          end do
  
          ! Step 3: compute columns of the inverse matrix C
          do k=1,n
            b(k)=1.0
            d(1) = b(1)
          ! Step 3a: Solve Ld=b using the forward substitution
            do i=2,n
              d(i)=b(i)
              do j=1,i-1
                d(i) = d(i) - L(i,j)*d(j)
              end do
            end do
          ! Step 3b: Solve Ux=d using the back substitution
            x(n)=d(n)/U(n,n)
            do i = n-1,1,-1
              x(i) = d(i)
              do j=n,i+1,-1
                x(i)=x(i)-U(i,j)*x(j)
              end do
              x(i) = x(i)/u(i,i)
            end do
          ! Step 3c: fill the solutions x(n) into column k of C
            do i=1,n
              c(i,k) = x(i)
            end do
            b(k)=0.0
          end do
        end SUBROUTINE
  !!!!!!!!!!!!!!!!!!!! SUBROUTINE ENDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


  !!!!!!!!!!!!!!!!!!!! SUBROUTINE STARTS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          SUBROUTINE DETERMINANTSOT(det,SOT)
            IMPLICIT none
            DOUBLE PRECISION :: SOT,det
            DIMENSION :: SOT(3,3)
           
  
            det = 0.D0
  
            det = det + SOT(1,1)*(SOT(2,2)*SOT(3,3) - 
     &       SOT(2,3)*SOT(3,2))
            det = det + -1.0*SOT(1,2)*(SOT(2,1)*SOT(3,3) -
     &        SOT(2,3)*SOT(3,1))
            det = det + SOT(1,3)*(SOT(2,1)*SOT(3,2) -
     &        SOT(2,2)*SOT(3,1))
  
  
          END SUBROUTINE

  !!!!!!!!!!!!!!!!!!!! SUBROUTINE ENDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine constitutive_calc_SchmidM(sd,sn,nslip,Sslip,Sslip_v)

        implicit none
       
        integer:: i,k,l,nslip
        DOUBLE PRECISION:: Sslip,sd,sn,
     &  Sslip_v   
        DIMENSION Sslip(12,3,3),sd(12,3),sn(12,3),
     &  Sslip_v(12,6)

          do i=1,nslip  ! iterate over slip systems
             do k=1,3     ! iterate over components of vector
               do l=1,3
                  Sslip(i,k,l)=sd(i,k)*sn(i,l)
               enddo
             enddo

             Sslip_v(i,1) = Sslip(i,1,1)
             Sslip_v(i,2) = Sslip(i,2,2)
             Sslip_v(i,3) = Sslip(i,3,3)
             Sslip_v(i,4) = Sslip(i,1,2)+Sslip(i,2,1)
             Sslip_v(i,5) = Sslip(i,2,3)+Sslip(i,3,2)
             Sslip_v(i,6) = Sslip(i,1,3)+Sslip(i,3,1)
          enddo


        end subroutine

       subroutine slip_rate (tau_slip,tauc_slip_new,gdot_slip,
     &       dgdot_dtaucslip)
C ********************************************************************
C Subroutine contains the constitutive equation for the slip
C    rate on each slip system
C Input: tau_slip      : shear stress on each slip system 
C   tauc_slip_new   : critical shear stress on each slip system
C Output: gdot_slip      : slip rate on each slip system
C    dgdot_dtaucslip: derivative of slip rate on each slip system
C ********************************************************************

      implicit none

       DOUBLE PRECISION:: tau_slip,tauc_slip_new,
     &      gdot_slip,dgdot_dtaucslip,n_slip,
     &  g0_slip
       DIMENSION tau_slip(12),tauc_slip_new(12),
     &      gdot_slip(12),dgdot_dtaucslip(12)

       integer:: i
      
       n_slip = (1.D0/0.012D0)   ! RATE CONSTANT 0.012 GOES HERE the denominator
       g0_slip = 0.001D0

       do i=1,12
        gdot_slip(i)=g0_slip*(abs(tau_slip(i))/tauc_slip_new(i))
     &    **n_slip*sign(1.D0,tau_slip(i))
        dgdot_dtaucslip(i)=g0_slip*(abs(tau_slip(i))/tauc_slip_new(i))
     &     **(n_slip-1) *n_slip/tauc_slip_new(i)
       enddo

       return
      end

      SUBROUTINE DETMYABC(aa,det)
          DOUBLE PRECISION:: aa
          DOUBLE PRECISION:: tmp,c
          DOUBLE PRECISION ::max,det
          integer:: i,k,l,m,num

          DIMENSION aa(6,6),c(6,6),num(6)
          n=6

          det = 1.D0

        do k=1,n
          max=aa(k,k);num(k)=k;
          do i=k+1,n 
            if(abs(max)<abs(aa(i,k))) then
              max=aa(i,k)
              num(k)=i
            endif
          enddo
         if (num(k)/=k) then
           do l=k,n 
              tmp=aa(k,l)
              aa(k,l)=aa(num(k),l)
              aa(num(k),l)=tmp
           enddo
          det=-1.*det
        endif
        do m=k+1,n
          c(m,k)=aa(m,k)/aa(k,k)
          do l=k,n 
            aa(m,l)=aa(m,l)-c(m,k)*aa(k,l)
          enddo
        enddo !There we made matrix triangular!	
      enddo
    
      do i=1,n
      det = det*aa(i,i)
      enddo
      return
      end subroutine DETMYABC


      subroutine hardening (tauc_slip_new,gdot_slip,dtauc_slip)
C *********************************************************************
C Subroutine calculates the increment in critical shear stress due 
C   to plastic deformation on each slip system
C Input: tauc_slip_new :critical shear stress needed for slip on each 
C        slip system
C   gdot_slip    :slip rate on each slip system
C Output: dtauc_slip   :increment of hardening due to slip on each 
C        slip system
C Local : selfhr
C *********************************************************************
      implicit none

      DOUBLE PRECISION:: tauc_slip_new,gdot_slip,
     &      dtauc_slip,h0,w0,tauc_sat,
     & hardening_matrix
      DOUBLE PRECISION:: selfhr
      integer:: i,j,k

      DIMENSION tauc_slip_new(12),gdot_slip(12),
     &      dtauc_slip(12),
     & hardening_matrix(12,12), selfhr(12)

      h0 = 180.D0
      w0 = 2.25D0
      tauc_sat = 148.D0

      hardening_matrix=1.4D0
      do i=1,10,3
        do j=1,3
          do k=1,3
       hardening_matrix(i-1+j,i-1+k)=1.0D0
          enddo
        enddo
      enddo

      do i=1,12
        selfhr(i)=h0*(abs((1.D0-tauc_slip_new(i)/
     &  tauc_sat))**w0)*sign(1.0,(1.D0-tauc_slip_new(i)/tauc_sat))
     &  *abs(gdot_slip(i))
      enddo
      dtauc_slip=matmul(hardening_matrix,selfhr)

      return
      end


      subroutine plastic_vel_grad(dt,Sslip,tau_slip,tauc_slip_new,Lp)
C *************************************************************
C Subroutine calculates the plastic velocity gradient given the
C   slip rates
C Input: dt     : time step
C   tau_slip    : shear stress on each slip system on each 
C         slip system
C   tauc_slip_new : critical shear stress needed for slip on each 
C         slip system
C Output: Lp     : plastic velocity gradient
C    gdot_slip    : slip rate on each slip system
C *************************************************************

      implicit none

      DOUBLE PRECISION:: dt,tau_slip,tauc_slip_new,
     &  Lp,gdot_slip,n_slip,g0_slip,
     &  Sslip

      DIMENSION tau_slip(12),tauc_slip_new(12),
     &  Lp(3,3),gdot_slip(12),
     &  Sslip(12,3,3)
      integer:: i

      n_slip = (1.D0/0.012D0)    ! Rate Constant 0.012 here the denominator
      g0_slip = 0.001D0

      Lp=0
      do i=1,12
        gdot_slip(i)=g0_slip*(abs(tau_slip(i))/tauc_slip_new(i))
     &     **n_slip*sign(1.0D0,tau_slip(i))
        Lp=Lp+gdot_slip(i)*Sslip(i,:,:)
      enddo

      return
      end

      SUBROUTINE CPFEM_Cauchy(Estar_v,Fe,C66,sigma_v)
C ***************************************************************
C Subroutine calculates the cauchy from the elastic strain tensor
C Input: Estar_v : elastic strain tensor (in vector form)
C   Fe    : elastic deformation gradient
C   C66    : Stiffness Tensor
C Output: cs    : cauchy stress
C Local: Tstar_v,Tstar,mm,det
C ***************************************************************

      implicit none

      DOUBLE PRECISION:: Estar_v,Fe,C66
      DOUBLE PRECISION:: det,mm,Tstar,sigma_v,
     &  CPFE_det   

      DIMENSION Estar_v(6),Fe(3,3),C66(6,6)
      DIMENSION mm(3,3),Tstar(3,3),sigma_v(6) 

      det = CPFE_det(Fe)
      CALL CPFE_6to33(matmul(C66,Estar_v),Tstar)
!      Tstar = math_6to33(matmul(C66,Estar_v))
      mm=matmul(matmul(Fe,Tstar),transpose(Fe))/det
!      sigma_v = math_33to6(mm)
      CALL CPFE_33to6(mm,sigma_v)

      return
      end SUBROUTINE CPFEM_Cauchy

c********************************************************************
c This routine calculates the determinant of a
c********************************************************************
      function  CPFE_det(a)

      implicit none
      DOUBLE PRECISION :: a, CPFE_det, v1, v2, v3
      DIMENSION a(3,3)
      v1 = a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2))
      v2 = a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1))
      v3 = a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))
      CPFE_det = v1-v2+v3
      return
      end function


      SUBROUTINE  CPFE_33to6(m33,mv_6)
      implicit none
c
      DOUBLE PRECISION:: m33, mv_6
      DIMENSION m33(3,3), mv_6(6)
c
      mv_6(1)=m33(1,1)
      mv_6(2)=m33(2,2)
      mv_6(3)=m33(3,3)
      mv_6(4)=m33(1,2)
      mv_6(5)=m33(2,3)
      mv_6(6)=m33(1,3)
      return
      end SUBROUTINE CPFE_33to6


c********************************************************************
c This routine coverts an array of 6 into a symmetric 3,3 matrix
c********************************************************************
      SUBROUTINE CPFE_6to33(v6,math_6to33)

      implicit none
c
      DOUBLE PRECISION:: math_6to33, v6
      DIMENSION math_6to33(3,3), v6(6)
c
      math_6to33(1,1)=v6(1)
      math_6to33(2,2)=v6(2)
      math_6to33(3,3)=v6(3)
      math_6to33(1,2)=v6(4)
      math_6to33(2,1)=v6(4)
      math_6to33(2,3)=v6(5)
      math_6to33(3,2)=v6(5)
      math_6to33(1,3)=v6(6)
      math_6to33(3,1)=v6(6)
      return
      end SUBROUTINE CPFE_6to33

      
      !********************************************************************************
      !**      This routine transforms the stiffness matrix    **
      !********************************************************************************
      SUBROUTINE CPFE_66to3333(C66,math_66to3333)

      implicit none

      DOUBLE PRECISION:: C66, math_66to3333
      DIMENSION C66(6,6), math_66to3333(3,3,3,3)

      math_66to3333(1,1,1,1)=C66(1,1)
      math_66to3333(1,1,2,2)=C66(1,2)
      math_66to3333(1,1,3,3)=C66(1,3) 
      math_66to3333(1,1,2,3)=C66(1,4)
      math_66to3333(1,1,3,2)=C66(1,4)
      math_66to3333(1,1,1,3)=C66(1,5) 
      math_66to3333(1,1,3,1)=C66(1,5)
      math_66to3333(1,1,1,2)=C66(1,6)
      math_66to3333(1,1,2,1)=C66(1,6) 
      math_66to3333(2,2,1,1)=C66(2,1)
      math_66to3333(2,2,2,2)=C66(2,2)
      math_66to3333(2,2,3,3)=C66(2,3) 
      math_66to3333(2,2,2,3)=C66(2,4)
      math_66to3333(2,2,3,2)=C66(2,4)
      math_66to3333(2,2,1,3)=C66(2,5) 
      math_66to3333(2,2,3,1)=C66(2,5)
      math_66to3333(2,2,1,2)=C66(2,6)
      math_66to3333(2,2,2,1)=C66(2,6) 
      math_66to3333(3,3,1,1)=C66(3,1)
      math_66to3333(3,3,2,2)=C66(3,2)
      math_66to3333(3,3,3,3)=C66(3,3) 
      math_66to3333(3,3,2,3)=C66(3,4)
      math_66to3333(3,3,3,2)=C66(3,4)
      math_66to3333(3,3,1,3)=C66(3,5) 
      math_66to3333(3,3,3,1)=C66(3,5)
      math_66to3333(3,3,1,2)=C66(3,6)
      math_66to3333(3,3,2,1)=C66(3,6) 
      math_66to3333(2,3,1,1)=C66(4,1)
      math_66to3333(3,2,1,1)=C66(4,1)
      math_66to3333(2,3,2,2)=C66(4,2) 
      math_66to3333(3,2,2,2)=C66(4,2)
      math_66to3333(2,3,3,3)=C66(4,3)
      math_66to3333(3,2,3,3)=C66(4,3)
      math_66to3333(2,3,2,3)=C66(4,4)
      math_66to3333(2,3,3,2)=C66(4,4)
      math_66to3333(3,2,2,3)=C66(4,4) 
      math_66to3333(3,2,3,2)=C66(4,4)
      math_66to3333(2,3,3,1)=C66(4,5)
      math_66to3333(2,3,1,3)=C66(4,5)
      math_66to3333(2,3,3,1)=C66(4,5)
      math_66to3333(3,2,1,3)=C66(4,5)
      math_66to3333(2,3,1,2)=C66(4,6) 
      math_66to3333(2,3,2,1)=C66(4,6)
      math_66to3333(3,2,1,2)=C66(4,6)
      math_66to3333(3,2,2,1)=C66(4,6) 
      math_66to3333(3,1,1,1)=C66(5,1)
      math_66to3333(1,3,1,1)=C66(5,1)
      math_66to3333(3,1,2,2)=C66(5,2) 
      math_66to3333(1,3,2,2)=C66(5,2)
      math_66to3333(3,1,3,3)=C66(5,3)
      math_66to3333(1,3,3,3)=C66(5,3)
      math_66to3333(3,1,2,3)=C66(5,4)
      math_66to3333(3,1,3,2)=C66(5,4)
      math_66to3333(1,3,2,3)=C66(5,4) 
      math_66to3333(1,3,3,2)=C66(5,4)
      math_66to3333(3,1,3,1)=C66(5,5)
      math_66to3333(3,1,1,3)=C66(5,5) 
      math_66to3333(1,3,3,1)=C66(5,5)
      math_66to3333(1,3,1,3)=C66(5,5)
      math_66to3333(3,1,1,2)=C66(5,6)
      math_66to3333(3,1,2,1)=C66(5,6)
      math_66to3333(1,3,1,2)=C66(5,6)
      math_66to3333(1,3,2,1)=C66(5,6)
      math_66to3333(1,2,1,1)=C66(6,1)
      math_66to3333(2,1,1,1)=C66(6,1)
      math_66to3333(1,2,2,2)=C66(6,2) 
      math_66to3333(2,1,2,2)=C66(6,2)
      math_66to3333(1,2,3,3)=C66(6,3)
      math_66to3333(2,1,3,3)=C66(6,3) 
      math_66to3333(1,2,2,3)=C66(6,4)
      math_66to3333(1,2,3,2)=C66(6,4)
      math_66to3333(2,1,2,3)=C66(6,4)
      math_66to3333(2,1,3,2)=C66(6,4)
      math_66to3333(1,2,3,1)=C66(6,5)
      math_66to3333(1,2,1,3)=C66(6,5) 
      math_66to3333(2,1,3,1)=C66(6,5)
      math_66to3333(2,1,1,3)=C66(6,5)
      math_66to3333(1,2,1,2)=C66(6,6)  
      math_66to3333(1,2,2,1)=C66(6,6)
      math_66to3333(2,1,1,2)=C66(6,6)
      math_66to3333(2,1,2,1)=C66(6,6)    
      return
      end SUBROUTINE CPFE_66to3333
      
          
      SUBROUTINE CPFE_3333to66(C3333,math_3333to66)
      !********************************************************************************
      !**      This routine transforms the stiffness matrix    **
      !********************************************************************************
      implicit none

      DOUBLE PRECISION ::math_3333to66, C3333
      DIMENSION math_3333to66(6,6), C3333(3,3,3,3)

      math_3333to66(1,1)=C3333(1,1,1,1)
      math_3333to66(1,2)=C3333(1,1,2,2)
      math_3333to66(1,3)=C3333(1,1,3,3)
      math_3333to66(1,4)=C3333(1,1,2,3)
      math_3333to66(1,5)=C3333(1,1,3,1)
      math_3333to66(1,6)=C3333(1,1,1,2)
      math_3333to66(2,1)=C3333(2,2,1,1)
      math_3333to66(2,2)=C3333(2,2,2,2)
      math_3333to66(2,3)=C3333(2,2,3,3)
      math_3333to66(2,4)=C3333(2,2,2,3)
      math_3333to66(2,5)=C3333(2,2,3,1)
      math_3333to66(2,6)=C3333(2,2,1,2)
      math_3333to66(3,1)=C3333(3,3,1,1)
      math_3333to66(3,2)=C3333(3,3,2,2)
      math_3333to66(3,3)=C3333(3,3,3,3)
      math_3333to66(3,4)=C3333(3,3,2,3)
      math_3333to66(3,5)=C3333(3,3,3,1)
      math_3333to66(3,6)=C3333(3,3,1,2)
      math_3333to66(4,1)=C3333(2,3,1,1)
      math_3333to66(4,2)=C3333(2,3,2,2)
      math_3333to66(4,3)=C3333(2,3,3,3)
      math_3333to66(4,4)=C3333(2,3,2,3)
      math_3333to66(4,5)=C3333(2,3,3,1)
      math_3333to66(4,6)=C3333(2,3,1,2)
      math_3333to66(5,1)=C3333(3,1,1,1)
      math_3333to66(5,2)=C3333(3,1,2,2)
      math_3333to66(5,3)=C3333(3,1,3,3)
      math_3333to66(5,4)=C3333(3,1,2,3)
      math_3333to66(5,5)=C3333(3,1,3,1)
      math_3333to66(5,6)=C3333(3,1,1,2)  
      math_3333to66(6,1)=C3333(1,2,1,1)
      math_3333to66(6,2)=C3333(1,2,2,2)
      math_3333to66(6,3)=C3333(1,2,3,3) 
      math_3333to66(6,4)=C3333(1,2,2,3)
      math_3333to66(6,5)=C3333(1,2,3,1)
      math_3333to66(6,6)=C3333(1,2,1,2) 
      return
      end SUBROUTINE CPFE_3333to66

  !!!!!!!!!!!!!!!!!!!! SUBROUTINE STARTS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        SUBROUTINE DOTPROD(dotab,a,b,n)
          !Uses VECTORS i;e one dimensional arrays
          IMPLICIT none
          INTEGER :: n,i
          DOUBLE PRECISION :: a,b,dotab
          DIMENSION a(n),b(n)
          dotab = 0.D0
          DO i = 1,n
            dotab = dotab + a(i)*b(i)
          END DO
        
          END SUBROUTINE
  !!!!!!!!!!!!!!!!!!!! SUBROUTINE ENDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      SUBROUTINE IMPLICITUPDATE(F_0,F_t,F_p_0,xs0,xm0,
     &   dtime,gamma_dot_0,
     &   threshold_0,Tstarn,C0,myprop,
     &  sigma,
     & threshold_t,Tstarn1,F_p_t,gamma_dot_t)


         IMPLICIT none


         ! INPUT INTERFACE

         DOUBLE precision ::F_0,F_t,F_p_0,xs0,xm0,dtime,gamma_dot_0,
     &   threshold_0,Tstarn,C0,myprop

         DIMENSION F_0(3,3),F_t(3,3),F_p_0(3,3),xs0(3,12),xm0(3,12),
     &  gamma_dot_0(12),threshold_0(12),Tstarn(3,3),C0(3,3,3,3),
     &  myprop(23)


        ! OUTPUT INTERFACE
        DOUBLE PRECISION :: sigma,threshold_t,Tstarn1,F_p_t,
     &  gamma_dot_t
        DIMENSION sigma(3,3),
     & threshold_t(12),Tstarn1(3,3),F_p_t(3,3),
     & gamma_dot_t(12)



       ! LOCAL VARIABLES

      DOUBLE PRECISION :: dt,     
     & Fg_new,     
     & Fp_old,     
     & Fp_new,
     & Fe,       
     & gdot_slip,    
     & tauc_slip_old,  
     & tauc_slip_new,  
     & Tstar_v, 
     & prop,
     & ETANTENSOR,
     & slist,
     & mlist

       INTEGER :: iconv, ising , nslip

      DIMENSION  Fg_new(3,3),     
     & Fp_old(3,3),     
     & Fp_new(3,3),
     & Fe(3,3),       
     & gdot_slip(12),    
     & tauc_slip_old(12),  
     & tauc_slip_new(12),  
     & Tstar_v(6), 
     & prop(23),
     & ETANTENSOR(3,3,3,3),
     & slist(12,3),
     & mlist(12,3)

      

C     ! Make the interface same now

      dt = dtime

      Fg_new = F_t

      Fp_old = F_p_0

      gdot_slip = gamma_dot_0

      tauc_slip_old = threshold_0


      CALL CPFE_33to6(Tstarn,Tstar_v)


      prop = myprop

      nslip = 12

      ETANTENSOR = C0

      slist = Transpose(xs0)

      mlist = Transpose(xm0)



         CALL NEWTON_RAPHSON(
     & dt,     
     & Fg_new,     
     & Fp_old,     
     & Fp_new,
     & Fe,       
     & gdot_slip,    
     & tauc_slip_old,  
     & tauc_slip_new,  
     & Tstar_v, 
     & iconv,
     & ising,          
     & nslip,
     & prop,
     & ETANTENSOR,
     & slist,
     & mlist)


      CALL CPFE_6to33(Tstar_v,Tstarn1)

      threshold_t = tauc_slip_new

      F_p_t = Fp_new

      call calc_Sig(Fe, Tstarn1, sigma)

      gamma_dot_t = gdot_slip



      END SUBROUTINE IMPLICITUPDATE


 !!!!!!!!!!!!!!!!!!!! SUBROUTINE ENDS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      SUBROUTINE IMPLICITUPDATEISO(F_0,F_t,F_p_0,xs0,xm0,
     &   dtime,gamma_dot_0,
     &   threshold_0,Tstarn,C0,myprop,
     &  sigma,
     & threshold_t,Tstarn1,F_p_t,gamma_dot_t,
     & bvec, alphavec,epscalar,
     & bvec_t, alphavec_t,epscalar_t)

      use diag3x3

         IMPLICIT none


         ! INPUT INTERFACE

         DOUBLE precision ::F_0,F_t,F_p_0,xs0,xm0,dtime,gamma_dot_0,
     &   threshold_0,Tstarn,C0,myprop

         DIMENSION F_0(3,3),F_t(3,3),F_p_0(3,3),xs0(3,12),xm0(3,12),
     &  gamma_dot_0(12),threshold_0(12),Tstarn(3,3),C0(3,3,3,3),
     &  myprop(23)

        DOUBLE PRECISION :: bvec, alphavec,epscalar
        DIMENSION bvec(6), alphavec(3)

        ! OUTPUT INTERFACE
        DOUBLE PRECISION :: sigma,threshold_t,Tstarn1,F_p_t,
     &  gamma_dot_t
        DIMENSION sigma(3,3),
     & threshold_t(12),Tstarn1(3,3),F_p_t(3,3),
     & gamma_dot_t(12)

        DOUBLE PRECISION :: bvec_t, alphavec_t,epscalar_t
        DIMENSION bvec_t(6), alphavec_t(3)


       ! LOCAL VARIABLES
        DOUBLE PRECISION :: lambda, mu, beta, H, Y0

        DOUBLE PRECISION :: two3,stwo3,ftol,TMP,
     & EA,EB,EC,D1,D2,DA,fyld,etat,mygamma
        INTEGER :: i,K,KB,KC,j



        DOUBLE PRECISION :: Fdot,Finv,L,M,D,eta,sig
        DIMENSION Fdot(3,3),Finv(3,3),L(3,3),M(6,3),
     & D(3,3),eta(3),sig(3)


        DOUBLE PRECISION:: EPS,Iden,ID3,delf,bmat,
     & b,w,wsorted,deps,sigtr,N,stress,EXPdeps,
     & wsort,SOT,QMAT,eigen,prop2
        DIMENSION Iden(3),ID3(3,3),delf(3,3),bmat(3,3),
     & b(6),w(3),wsorted(3),deps(3),sigtr(3),N(3),
     & stress(6),EXPdeps(3),wsort(3),SOT(3,3),QMAT(3,3),
     & eigen(3),prop2(2)




      
        lambda = 110.0E3
        mu = 80.0E3
        beta = myprop(21)
        H = myprop(22)
        Y0 = myprop(23)

        prop2(1) = lambda
        prop2(2) = mu
        call NEOHOOKCOMPNAMPLAST(sigma,prop2,F_0,F_t,
     1 bvec,bvec_t,alphavec,alphavec_t,epscalar,epscalar_t)


C  21	    FORMAT(E18.6)
C	        do i=1,3
C              do j=1,3
C                WRITE(*, FMT=21 ,advance = 'no') sigma(i,j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)

C	      prop2(1) = 0.5
C        prop2(2) = 0.1
C        call NEOHOOKCOMP(sigma,prop2,F_0,F_t)

C        stress(1) = 4.0
C        stress(2) = 1.0
C        stress(3) = 2.0
C        stress(4) = 3.0
C        stress(5) = 6.0
C        stress(6) = 5.0

C        call sort_bubble(6,stress,b)

C  21	    FORMAT(E18.6)
C	        do i=1,1
C              do j=1,6
C                WRITE(*, FMT=21 ,advance = 'no') b(j)
C              end do
C                WRITE(*,*) 
C         end do
C         WRITE(*,*)





      END SUBROUTINE IMPLICITUPDATEISO


      subroutine sort_bubble(num, a, b)
       implicit none
       integer :: num
       real(8), intent(in)  :: a(num)
       real(8), intent(out) :: b(num)
       integer :: i, j
       real(8) :: w

        b(:) = a(:)

       do i = 1, num - 1
         do j = num, i + 1, -1
           if (b(j) >= b(j - 1)) cycle
            w        = b(j - 1)
            b(j - 1) = b(j)
           b(j)     = w
         end do
       end do
      end subroutine sort_bubble


!     Codes for singular value decomposition
!     Numerical Recipies in F77
!     https://websites.pmc.ucsc.edu/~fnimmo/eart290c_17/NumericalRecipesinF77.pdf
!  
!     SVDcmp subroutine
!     Given a matrix (1:m,1:n) with physical dimensions mp by np,
!     this routine computes its singular value decomposition,
!     A = U W VT.  The matrix U replaces A on output.  The diagonal
!     matrix of singular values W is output as a vector w(1:n)
!     The matrix V (not the transpose VT) is the output as V(1:n,1:n) 
!
      subroutine svdcmp(A,m,n,mp,np,w,V,err)
C      use errors, only: error
      implicit none
      integer, intent(in) :: m,mp,n,np
      real(8), intent(inout) :: A(mp,np)
      real(8), intent(out) :: V(np,np), w(np)
      integer, intent(out) :: err
      integer, parameter :: nmax=1000
!     uses pythag
      integer i,its,j,jj,k,l,nm
      real(8) anorm,c,f,g,h,s,scale,x,y,z,rv1(nmax),pyt
!     initialize error flag
      err=0
!
      g=0.0
      scale=0.0
      anorm=0.0
      do 25 i=1,n
        l=i+1
        rv1(i)=scale*g
        g=0.0
        s=0.0
        scale=0.0
        if(i.le.m)then
          do 11 k=i,m
            scale=scale+abs(A(k,i))
11        continue
          if(scale.ne.0.0)then
            do 12 k=i,m
              A(k,i)=A(k,i)/scale
              s=s+A(k,i)*A(k,i)
12          continue
            f=A(i,i)
            g=-sign(sqrt(s),f)
            h=f*g-s
            A(i,i)=f-g
            do 15 j=l,n
              s=0.0
              do 13 k=i,m
                s=s+A(k,i)*A(k,j)
13            continue
              f=s/h
              do 14 k=i,m
                A(k,j)=A(k,j)+f*A(k,i)
14            continue
15          continue
            do 16 k=i,m
              A(k,i)=scale*A(k,i)
16          continue
          endif
        endif
        w(i)=scale *g
        g=0.0
        s=0.0
        scale=0.0
        if((i.le.m).and.(i.ne.n))then
          do 17 k=l,n
            scale=scale+abs(A(i,k))
17        continue
          if(scale.ne.0.0)then
            do 18 k=l,n
              A(i,k)=A(i,k)/scale
              s=s+A(i,k)*A(i,k)
18          continue
            f=A(i,l)
            g=-sign(sqrt(s),f)
            h=f*g-s
            A(i,l)=f-g
            do 19 k=l,n
              rv1(k)=A(i,k)/h
19          continue
            do 23 j=l,m
              s=0.0
              do 21 k=l,n
                s=s+A(j,k)*A(i,k)
21            continue
              do 22 k=l,n
                A(j,k)=A(j,k)+s*rv1(k)
22            continue
23          continue
            do 24 k=l,n
              A(i,k)=scale*A(i,k)
24          continue
          endif
        endif
        anorm=max(anorm,(abs(w(i))+abs(rv1(i))))
25    continue
      do 32 i=n,1,-1
        if(i.lt.n)then
          if(g.ne.0.0)then
            do 26 j=l,n
              V(j,i)=(A(i,j)/A(i,l))/g
26          continue
            do 29 j=l,n
              s=0.0
              do 27 k=l,n
                s=s+A(i,k)*V(k,j)
27            continue
              do 28 k=l,n
                V(k,j)=V(k,j)+s*V(k,i)
28            continue
29          continue
          endif
          do 31 j=l,n
            V(i,j)=0.0
            V(j,i)=0.0
31        continue
        endif
        V(i,i)=1.0
        g=rv1(i)
        l=i
32    continue
      do 39 i=min(m,n),1,-1
        l=i+1
        g=w(i)
        do 33 j=l,n
          A(i,j)=0.0
33      continue
        if(g.ne.0.0)then
          g=1.0/g
          do 36 j=l,n
            s=0.0
            do 34 k=l,m
              s=s+A(k,i)*A(k,j)
34          continue
            f=(s/A(i,i))*g
            do 35 k=i,m
              A(k,j)=A(k,j)+f*A(k,i)
35          continue
36        continue
          do 37 j=i,m
            A(j,i)=A(j,i)*g
37        continue
        else
          do 38 j= i,m
            A(j,i)=0.0
38        continue
        endif
        A(i,i)=A(i,i)+1.0
39    continue
      do 49 k=n,1,-1
        do 48 its=1,30
          do 41 l=k,1,-1
            nm=l-1
            if((abs(rv1(l))+anorm).eq.anorm)  goto 2
            if((abs(w(nm))+anorm).eq.anorm)  goto 1
41        continue
1         c=0.0
          s=1.0
          do 43 i=l,k
            f=s*rv1(i)
            rv1(i)=c*rv1(i)
            if((abs(f)+anorm).eq.anorm) goto 2
            g=w(i)
            call pythag(f,g,h)
            w(i)=h
            h=1.0/h
            c= (g*h)
            s=-(f*h)
            do 42 j=1,m
              y=A(j,nm)
              z=A(j,i)
              A(j,nm)=(y*c)+(z*s)
              A(j,i)=-(y*s)+(z*c)
42          continue
43        continue
2         z=w(k)
          if(l.eq.k)then
            if(z.lt.0.0)then
              w(k)=-z
              do 44 j=1,n
                V(j,k)=-V(j,k)
44            continue
            endif
            goto 3
          endif
          if(its.eq.30) then !pause 'no convergence in svdcmp'
              err=1
          endif
          x=w(l)
          nm=k-1
          y=w(nm)
          g=rv1(nm)
          h=rv1(k)
          f=((y-z)*(y+z)+(g-h)*(g+h))/(2.0*h*y)
          call pythag(f,1.0d+0,g)
          f=((x-z)*(x+z)+h*((y/(f+sign(g,f)))-h))/x
          c=1.0
          s=1.0
          do 47 j=l,nm
            i=j+1
            g=rv1(i)
            y=w(i)
            h=s*g
            g=c*g
            call pythag(f,h,z)
            rv1(j)=z
            c=f/z
            s=h/z
            f= (x*c)+(g*s)
            g=-(x*s)+(g*c)
            h=y*s
            y=y*c
            do 45 jj=1,n
              x=V(jj,j)
              z=V(jj,i)
              V(jj,j)= (x*c)+(z*s)
              V(jj,i)=-(x*s)+(z*c)
45          continue
            call pythag(f,h,z)
            w(j)=z
            if(z.ne.0.0)then
              z=1.0/z
              c=f*z
              s=h*z
            endif
            f= (c*g)+(s*y)
            x=-(s*g)+(c*y)
            do 46 jj=1,m
              y=A(jj,j)
              z=A(jj,i)
              A(jj,j)= (y*c)+(z*s)
              A(jj,i)=-(y*s)+(z*c)
46          continue
47        continue
          rv1(l)=0.0
          rv1(k)=f
          w(k)=x
48      continue
3       continue
49    continue
      return
      end subroutine svdcmp
!     (C) Copr. 1986-92 Numerical Recipes Software
!
!
!
!
!
!
      subroutine pythag(a,b,pyt)
      implicit none
      real(8), intent(in):: a,b
      real(8), intent(out):: pyt
      real(8) absa,absb
      absa=abs(a)
      absb=abs(b)
      if(absa.gt.absb)then
        pyt=absa*sqrt(1.+(absb/absa)**2)
      else
        if(absb.eq.0.)then
          pyt=0.
        else
          pyt=absb*sqrt(1.+(absa/absb)**2)
        endif
      endif
      return
      end subroutine pythag
!     (C) Copr. 1986-92 Numerical Recipes Software
!