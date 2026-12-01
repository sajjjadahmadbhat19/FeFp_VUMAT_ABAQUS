      subroutine fengy3(d,detf,u,up,upp, ha,hp,hpp, isw)

!-----[--.----+----.----+----.-----------------------------------------]
!     Purpose: Compute pressure-entropy function

!     Inputs:
!       d(*)        - Material parameter array
!       detf        - Deformation gradient
!       isw         - Function type: 1 - K*[ 0.5*( J^2 - 1 ) - ln(J) ]
!                                    2 - K*[ 0.5*( J - 1 )^2 ]
!                                    3 - K*[ 0.5*( ln(J) )^2 ]

!     Outputs:
!       u           - Internal energy
!       up          - First derivative of internal energy
!       upp         - Second derivative of internal energy
!       ha          - Augmentation function
!       hp          - First derivative of augmentation function
!       hpp         - Second derivative of augmentation function
!-----[--.----+----.----+----.-----------------------------------------]
      implicit  none

      include  'augdat.h'

      integer       :: isw
      real (kind=8) :: d1, detf, u, up, upp, ha, hp, hpp

      real (kind=8) :: d(*)

      save

!     Perform (augmented) iteration on penalty
      d1    = augf*d(21)

!     Free energy function
!     Psi   = U(J) -3*alpha*J*U'(J)*[T - T_ref]

!     up    = partial_J ( Psi )
!     upp   = [ partial_J ( J partial_J Psi ) - up ]/J
!           =   partial^2_J ( Psi )/J

!     Current volumetric functions are:

!     Model 1.) U(J) = K*0.5*(J^2-1) - K*(log J)
      if    (isw.eq.1) then

        u   = 0.5d0*d1*(0.5d0*detf**2 - 0.5d0 - log(abs(detf)))
        up  = 0.5d0*d1*( detf - 1.d0/detf    )
        upp = 0.5d0*d1*( 1.d0 + 1.d0/detf**2 )

!     Model 2.) U(J) = K*0.5*(J-1)^2
      elseif(isw.eq.2) then

        u   = d1*(detf - 1.d0)**2*0.5d0
        up  = d1*(detf - 1.d0)
        upp = d1

!     Model 3.) U(J) = K*0.5*(log J)^2
      elseif(isw.eq.3) then

!       up  = ( d1*log( detf ) - 3*K*alpha*(T - Tref) )/detf
        u   = d1*log(abs(detf))**2*0.5d0
        up  = d1*log(abs(detf)) / detf
        upp = ( d1/detf  - up )/detf

      endif

!     Augmented Lagrangian function and derivatives
!     Current augmented Lagrangian function is

!     Model 1.) h(J) = (J - 1)
      ha  = detf - 1.d0
      hp  = 1.0d0
      hpp = 0.0d0

      end subroutine fengy3


      subroutine stvk(d, detf, fa,df, sig,ds, energy)

!     Purpose St. Venant-Kirchhoff Material: Orthotropic

!     Input:
!       d(*)    - Moduli and Poisson ratios
!       fa(9)   - Deformation gradient at time: t_n+a
!       df(9)   - Incremental Deformation gradient at time: t_n+a

!     Outputs:
!       sig(6)  - Cauchy stress
!       ds(6,6) - Spatial moduli
!       energy  - Energy density
!-----[--.----+----.----+----.-----------------------------------------]
      implicit  none

      include  'debugs.h'
      include  'ddata.h'

      integer       :: i,j
      real (kind=8) :: detf, fac1,fac2, energy, dot
      real (kind=8) :: d(*), fa(9), df(9),  dm(6,6), ss(6), ee(6)
      real (kind=8) :: fn(9),f1(9), sig(6), ds(6,6), tl(6,6),tr(6,6)

      save

!     Set moduli

      do i = 1,6
        do j = 1,6
          dm(i,j) = 0.0d0
        end do
      end do
      do i = 1,3
        dm(i  ,i  ) = d(i+20)
        dm(i+3,i+3) = d(i+26)
      end do

      do i = 1,3
        j       = mod(i,3) + 1
        dm(i,j) = d(i+23)
        dm(j,i) = d(i+23)
      end do

!     Compute factors for updates
      if(energy.ge.0.0d0) then
        fac1 = 0.5d0 * theta(3)
        fac2 = 1.d0/theta(3) - 1.d0
      else
        fac1 = 0.5d0
        fac2 = 0.0d0
      endif

!     Compute deformation gradients at t_n and t_n+1
      do i = 1,9
        fn(i) = fa(i) -      df(i)
        f1(i) = fa(i) + fac2*df(i)
      end do

!     Compute Green-Lagrange strains
      fac2  = 0.5d0 - fac1

      ee(1) = fac1*(f1(1)*f1(1) + f1(2)*f1(2) + f1(3)*f1(3))
     &      + fac2*(fn(1)*fn(1) + fn(2)*fn(2) + fn(3)*fn(3)) - 0.5d0
      ee(2) = fac1*(f1(4)*f1(4) + f1(5)*f1(5) + f1(6)*f1(6))
     &      + fac2*(fn(4)*fn(4) + fn(5)*fn(5) + fn(6)*fn(6)) - 0.5d0
      ee(3) = fac1*(f1(7)*f1(7) + f1(8)*f1(8) + f1(9)*f1(9))
     &      + fac2*(fn(7)*fn(7) + fn(8)*fn(8) + fn(9)*fn(9)) - 0.5d0

      fac1  = fac1 + fac1
      fac2  = fac2 + fac2

      ee(4) = fac1*(f1(1)*f1(4) + f1(2)*f1(5) + f1(3)*f1(6))
     &      + fac2*(fn(1)*fn(4) + fn(2)*fn(5) + fn(3)*fn(6))
      ee(5) = fac1*(f1(4)*f1(7) + f1(5)*f1(8) + f1(6)*f1(9))
     &      + fac2*(fn(4)*fn(7) + fn(5)*fn(8) + fn(6)*fn(9))
      ee(6) = fac1*(f1(7)*f1(1) + f1(8)*f1(2) + f1(9)*f1(3))
     &      + fac2*(fn(7)*fn(1) + fn(8)*fn(2) + fn(9)*fn(3))

!     Compute 2nd P-K stress
      do i = 1,6
        ss(i) = 0.0d0
        do j = 1,6
          ss(i) = ss(i) + dm(i,j)*ee(j)
        end do
      end do

!     Push to current configuration
      if(energy.ge.0.0d0) then

        call tranr4(fa,fa,tl)
        call tranr4(f1,fa,tr)
        call pushr4(tl,tr,dm, ds,detf)
        call pushr2(fa,ss,sig,detf)

      if(debug) then
        call mprint(f1,3,3,3,'F1')
        call mprint(fn,3,3,3,'Fn')
        call mprint(tl,6,6,6,'TL')
        call mprint(tr,6,6,6,'TR')
        call mprint(ds,6,6,6,'DS')
      endif

!     Compute energy density
      else
        energy = 0.5d0*dot(ss,ee,6)
      endif

      end subroutine stvk