!!! **** The T-matrix of a spheroid

! ----------------------------------------------------------------------
! This file is a Fortran 90 version of those parts of the T-matrix code
! by M. I. Mishchenko that are needed for spheroids.  It was derived
! from the file ampld.lp.f in the pytmatrix package by Jussi Leinonen,
!
!     https://github.com/jleinonen/pytmatrix          (MIT license)
!
! which is a modified version of Mishchenko's code for particles in a
! fixed orientation.  The header of that file states that the
! requirement of non-profit use has been dropped with the permission of
! M. I. Mishchenko.  The method is described in
!
!     Mishchenko & Travis (1998), JQSRT 60, 309
!     Mishchenko (2000), Applied Optics 39, 1026
!     Mishchenko, Travis & Lacis (2002), Scattering, Absorption, and
!        Emission of Light by Small Particles, chapter 5
!
! and publications that use it should cite the first of these papers.
!
! What is different from the original:
!
! - Only spheroids are treated.  Cylinders, Chebyshev particles and
!   generalized Chebyshev particles (rain drops) have been removed.
!   Spheroids have a plane of symmetry perpendicular to the axis of
!   rotation, and the code makes use of this without checking.
! - All arrays are allocated in the size needed, and no data is kept
!   between calls.  The code can therefore be used by several threads
!   at the same time.
! - Complex numbers are used, where the original has separate variables
!   for real and imaginary parts.
! - The T-matrix is obtained by solving a set of linear equations, see
!   solve_linear.  The original computes the inverse of a matrix with
!   LAPACK routines.  Compared with a computation in quadruple
!   precision, the elements of the T-matrix are much more accurate in
!   this way, by many orders of magnitude for large particles.
! - The T-matrix is returned in double precision, and with all
!   azimuthal orders in a single array.
! - The search for a converged solution gives up when the order of the
!   expansion has grown to 2*nstart+10, see tmatrix_spheroid.
! - A solution is rejected if the T-matrix changes too much when the
!   number of quadrature points is changed, which is a sign of rounding
!   errors.  The original only looks at the cross sections.
! - The routines for the amplitude matrix in a fixed orientation are
!   not included.  Everything they need is in the T-matrix.
!
! The equations themselves, the way the integrals are computed, and the
! convergence procedure are those of the original.  The cross sections
! agree with those of the original to 9 digits or more.
! ----------------------------------------------------------------------

module TMatrix
  use Defs, only: dp,pi
  implicit none
  private
  public :: tmatrix_spheroid

  ! ----------------------------------------------------------------------
  ! Limits for the search for a converged solution
  ! ----------------------------------------------------------------------
  integer, parameter :: nmax_limit   = 100 ! largest order of the expansion
  integer, parameter :: ngauss_limit = 500 ! most quadrature points, per hemisphere
  integer, parameter :: ndgs         = 2   ! quadrature points per order, at first
  real (kind=dp), parameter :: noise_limit = 1d-3 ! see tmatrix_spheroid

  ! ----------------------------------------------------------------------
  ! Everything about the particle that does not depend on the azimuthal
  ! order m: the surface at the quadrature points, and the radial
  ! functions on it.  With i we count the quadrature points, with n the
  ! orders from 1 to nmax.  Only the hemisphere cos(theta)<0 is stored,
  ! the other one follows from the mirror symmetry.
  ! ----------------------------------------------------------------------
  type surface
     integer                        :: nmax       ! largest order n
     integer                        :: ngauss     ! nr of quadrature points
     real (kind=dp)                 :: wvno       ! wavenumber k = 2 pi/lambda
     complex (kind=dp)              :: mref       ! refractive index
     real (kind=dp),    allocatable :: x(:),w(:)  ! cos(theta_i), and weights
     real (kind=dp),    allocatable :: r2(:)      ! r^2, r is the distance to the center
     real (kind=dp),    allocatable :: dr(:)      ! (dr/dtheta) / r
     real (kind=dp),    allocatable :: j(:,:)     ! j_n(kr), spherical Bessel function
     real (kind=dp),    allocatable :: y(:,:)     ! y_n(kr), spherical Neumann function
     real (kind=dp),    allocatable :: dj(:,:)    ! [x j_n(x)]'/x at x=kr
     real (kind=dp),    allocatable :: dy(:,:)    ! [x y_n(x)]'/x at x=kr
     complex (kind=dp), allocatable :: jm(:,:)    ! j_n(mkr), inside the particle
     complex (kind=dp), allocatable :: djm(:,:)   ! [x j_n(x)]'/x at x=mkr
  end type surface

contains

  subroutine tmatrix_spheroid(rad,lam,mref,ba,delta,nmax,T,cext,csca,ierr)
    ! ----------------------------------------------------------------------
    ! Compute the T-matrix of a spheroid.
    !
    ! INPUT
    !   rad        Radius of the sphere with the same volume
    !   lam        Wavelength, in the same units as RAD
    !   mref       Complex refractive index, with positive imaginary part
    !   ba         Axis ratio b/a, where a is the symmetry axis: >1 is an
    !              oblate spheroid, <1 a prolate one
    !   delta      Requested relative accuracy of the cross sections
    !
    ! OUTPUT
    !   nmax       Largest order n in the T-matrix
    !   T          T(i,m,n,n'), the T-matrix in the frame of the particle,
    !              where the z-axis is the symmetry axis.  The index
    !              i=1,2,3,4 stands for T11,T12,T21,T22.  m runs from 0 to
    !              nmax, and n and n' from 1 to nmax.  Elements with n<m
    !              or n'<m are zero.  For negative m, the T-matrix follows
    !              from T11(-m)=T11(m), T22(-m)=T22(m), T12(-m)=-T12(m),
    !              and T21(-m)=-T21(m).  It is allocated here.
    !   cext,csca  Extinction and scattering cross section of randomly
    !              oriented particles, in units of RAD^2
    !   ierr       0 if all is well, 1 if no converged solution was found,
    !              or if it is spoiled by rounding errors.  In that case,
    !              T is not allocated.
    !
    ! METHOD
    !   The solution is an expansion in vector spherical wave functions
    !   up to order nmax, with coefficients from integrals over the surface
    !   that are computed with ngauss quadrature points per hemisphere.
    !   Both numbers have to be large enough, but not larger, because the
    !   problem becomes ill-conditioned.  As in the original code, we first
    !   increase nmax, with ngauss=ndgs*nmax, until the cross sections stop
    !   changing.  Then we do the same with ngauss.  During this search,
    !   only the part m=0 of the T-matrix is computed, the cross sections
    !   are estimated from it, and what we call cross section is in units
    !   of lam^2/(2 pi).  When the search is done, we check the solution
    !   for rounding errors, and compute the T-matrix for all m.
    ! ----------------------------------------------------------------------
    real (kind=dp)                 :: rad,lam,ba,delta,cext,csca
    complex (kind=dp)              :: mref
    integer                        :: nmax,ierr
    complex (kind=dp), allocatable :: T(:,:,:,:)

    type(surface)                  :: s
    complex (kind=dp), allocatable :: Tm(:,:)    ! The T-matrix for one m
    complex (kind=dp), allocatable :: Tprev(:,:) ! with one quadrature point less
    integer                        :: nstart,nlast,ngauss,ng,m,nm,n,n1,n2
    real (kind=dp)                 :: x,qext,qsca,qext1,qsca1,fac,noise
    logical                        :: converged

    ierr = 1

    ! ----------------------------------------------------------------------
    ! Find the order nmax
    ! ----------------------------------------------------------------------
    ! We start with an order that is known to be too small.  If the
    ! solution has not converged at nlast, it never will.
    x      = 2d0*pi*rad/lam
    nstart = max( 4, int(x+4.05d0*x**0.333333d0) )
    if (nstart .ge. nmax_limit) return
    nlast  = min( nmax_limit, 2*nstart+10 )

    qext1 = 0d0; qsca1 = 0d0
    converged = .false.
    do n=nstart,nlast
       nmax   = n
       ngauss = ndgs*nmax
       call tmatrix_surface (s,nmax,ngauss,rad,lam,mref,ba)
       call tmatrix_one_m   (s,0,Tm)
       call cross_sections_m0()
       converged = ( (abs((qsca1-qsca)/qsca) .le. delta) .and. &
            &        (abs((qext1-qext)/qext) .le. delta) )
       qext1 = qext; qsca1 = qsca
       if (converged) exit
    enddo
    if (.not. converged) return

    ! ----------------------------------------------------------------------
    ! Find the number of quadrature points
    ! ----------------------------------------------------------------------
    do ng=ngauss+1,ngauss_limit
       ngauss = ng
       Tprev  = Tm
       call tmatrix_surface (s,nmax,ngauss,rad,lam,mref,ba)
       call tmatrix_one_m   (s,0,Tm)
       call cross_sections_m0()
       converged = ( (abs((qsca1-qsca)/qsca) .le. delta) .and. &
            &        (abs((qext1-qext)/qext) .le. delta) )
       qext1 = qext; qsca1 = qsca
       noise = maxval(abs(Tm-Tprev)) / maxval(abs(Tm))
       if (converged) exit
    enddo

    ! ----------------------------------------------------------------------
    ! Check for rounding errors
    ! ----------------------------------------------------------------------
    ! The surface integrals are sums of large terms that cancel, more so
    ! for higher orders.  The rounding errors grow rapidly with nmax, and
    ! in the end no solution is found at all.  Shortly before that, the
    ! cross sections still look fine, but the elements of the T-matrix do
    ! already have large errors.  This shows when we compare the T-matrix
    ! for two numbers of quadrature points.  We have tested this against a
    ! computation in quadruple precision: the actual errors are up to a
    ! factor of 15 larger than the change we measure here.
    if (noise .gt. noise_limit) return

    ! ----------------------------------------------------------------------
    ! Compute the T-matrix for all m, and the cross sections
    ! ----------------------------------------------------------------------
    ! Tm has four blocks, each with nm orders n=m...nmax, or n=1...nmax
    ! for m=0.  We have the matrix for m=0 already.  For random orientation,
    ! extinction is the trace of the T-matrix, and scattering the sum over
    ! the squares of all its elements.  Negative m give the same as
    ! positive m, which is the factor 2.
    allocate(T(4,0:nmax,nmax,nmax))
    T    = 0d0
    qext = 0d0; qsca = 0d0
    do m=0,nmax
       if (m .gt. 0) call tmatrix_one_m(s,m,Tm)
       nm  = nmax - max(m,1) + 1
       fac = 2d0
       if (m .eq. 0) fac = 1d0
       do n2=1,nm
          do n1=1,nm
             T(1,m,n1+nmax-nm,n2+nmax-nm) = Tm(n1   ,n2   )
             T(2,m,n1+nmax-nm,n2+nmax-nm) = Tm(n1   ,n2+nm)
             T(3,m,n1+nmax-nm,n2+nmax-nm) = Tm(n1+nm,n2   )
             T(4,m,n1+nmax-nm,n2+nmax-nm) = Tm(n1+nm,n2+nm)
          enddo
       enddo
       do n=1,2*nm
          qext = qext + fac * real(Tm(n,n))
       enddo
       qsca = qsca + fac * sum( real(Tm)**2 + aimag(Tm)**2 )
    enddo
    cext = -lam**2/(2d0*pi) * qext
    csca =  lam**2/(2d0*pi) * qsca
    ierr = 0

  contains
    subroutine cross_sections_m0()
      ! Estimate of the cross sections from the diagonal of the T-matrix
      ! for m=0.  Only used to see if the solution has converged.
      integer :: n
      qext = 0d0; qsca = 0d0
      do n=1,nmax
         qsca = qsca + (2*n+1) * ( abs(Tm(n,n))**2 + abs(Tm(n+nmax,n+nmax))**2 )
         qext = qext + (2*n+1) * real( Tm(n,n) + Tm(n+nmax,n+nmax) )
      enddo
    end subroutine cross_sections_m0
  end subroutine tmatrix_spheroid

  subroutine tmatrix_surface(s,nmax,ngauss,rad,lam,mref,ba)
    ! ----------------------------------------------------------------------
    ! Set up the quadrature points on the surface of a spheroid, and
    ! compute the radial functions there, for orders up to NMAX and with
    ! NGAUSS points per hemisphere.  See the definition of the type
    ! surface for what is computed, and tmatrix_spheroid for the other
    ! arguments.
    ! ----------------------------------------------------------------------
    type(surface)                  :: s
    integer                        :: nmax,ngauss
    real (kind=dp)                 :: rad,lam,ba
    complex (kind=dp)              :: mref

    integer                        :: i,nextra,nextram
    real (kind=dp)                 :: b,c,rr,kr,krmax,mkrmax
    real (kind=dp),    allocatable :: xg(:),wg(:)
    complex (kind=dp), allocatable :: cj(:),cdj(:)

    if (allocated(s%x)) deallocate(s%x,s%w,s%r2,s%dr,s%j,s%y,s%dj,s%dy,s%jm,s%djm)
    allocate(s%x(ngauss),s%w(ngauss),s%r2(ngauss),s%dr(ngauss))
    allocate(s%j (ngauss,nmax),s%y (ngauss,nmax),s%jm (ngauss,nmax))
    allocate(s%dj(ngauss,nmax),s%dy(ngauss,nmax),s%djm(ngauss,nmax))
    allocate(xg(2*ngauss),wg(2*ngauss),cj(nmax),cdj(nmax))

    s%nmax   = nmax
    s%ngauss = ngauss
    s%wvno   = 2d0*pi/lam
    s%mref   = mref

    ! The quadrature points in cos(theta), we keep the half with x<0
    call gauss_legendre(-1d0,1d0,xg,wg,2*ngauss)
    s%x = xg(1:ngauss)
    s%w = wg(1:ngauss)

    ! The surface r(theta).  The spheroid has the semi-axes a along the
    ! symmetry axis and b perpendicular to it, with a*b^2 = rad^3.
    b = rad * ba**(1d0/3d0)
    do i=1,ngauss
       c       = s%x(i)
       rr      = 1d0 / ( (1d0-c**2) + (ba*c)**2 )
       s%r2(i) = b**2 * rr
       s%dr(i) = rr * c * sqrt(1d0-c**2) * (ba**2-1d0)
    enddo

    ! The Bessel functions are computed by downward recursion.  It has to
    ! start nextra orders above nmax, more for larger arguments.
    krmax   = s%wvno * sqrt(maxval(s%r2))
    mkrmax  = max( krmax*abs(mref), real(nmax,dp) )
    nextra  = int( 1.2d0*sqrt(max(krmax,real(nmax,dp))) + 3d0 )
    nextram = int( mkrmax + 4d0*mkrmax**0.33333d0 + 1.2d0*sqrt(mkrmax) ) - nmax + 5
    do i=1,ngauss
       kr = s%wvno * sqrt(s%r2(i))
       call bessel_j(dcmplx(kr,0d0),nmax,nextra,cj,cdj)
       s%j(i,:)  = real(cj)
       s%dj(i,:) = real(cdj)
       call bessel_y(kr,nmax,s%y(i,:),s%dy(i,:))
       call bessel_j(kr*mref,nmax,nextram,s%jm(i,:),s%djm(i,:))
    enddo

    deallocate(xg,wg,cj,cdj)
  end subroutine tmatrix_surface

  subroutine tmatrix_one_m(s,m,Tm)
    ! ----------------------------------------------------------------------
    ! Compute the T-matrix for the azimuthal order M.
    !
    ! INPUT
    !   s          The surface of the particle, from tmatrix_surface
    !   m          Azimuthal order, 0...nmax
    !
    ! OUTPUT
    !   Tm         The T-matrix for this m.  It has the size 2*nm, where
    !              nm is the number of orders n=max(m,1)...nmax, and is
    !              made of four blocks:    T11  T12
    !                                      T21  T22
    !              It is allocated here.
    !
    ! METHOD
    !   The T-matrix is T = -RgQ Q^(-1).  The elements of the matrix Q are
    !   integrals over the surface of the particle, of products of two
    !   vector spherical wave functions: one for the field inside the
    !   particle, with the Bessel function j_n'(mkr), and one for the
    !   scattered field, with the Hankel function h_n(kr).  RgQ is the
    !   same with j_n(kr) instead of h_n(kr).  We compute both in one go,
    !   in arrays with an index 1 for Q and 2 for RgQ.
    !   See Mishchenko, Travis & Lacis (2002), section 5.8.
    ! ----------------------------------------------------------------------
    type(surface)                  :: s
    integer                        :: m
    complex (kind=dp), allocatable :: Tm(:,:)

    integer           :: nmax,ngauss,n0,nm,n,n1,n2,k1,k2,i,iq
    real (kind=dp)    :: sgn,an1,an2,a11,a12,a21,a22,e1,e2,f1,f2
    complex (kind=dp) :: ci,kk,kkm,jm2,djm2
    complex (kind=dp) :: f(2),df(2)           ! radial function for Q and RgQ
    complex (kind=dp) :: A(2,2,2)             ! the four integrals, for Q and RgQ
    complex (kind=dp) :: J11,J12,J21,J22
    real (kind=dp),    allocatable :: an(:)       ! n(n+1)
    real (kind=dp),    allocatable :: norm(:)     ! sqrt((2n+1)/(n(n+1)))
    real (kind=dp),    allocatable :: dv1(:),dv2(:)
    real (kind=dp),    allocatable :: d1(:,:)     ! d^n_0m(theta_i)
    real (kind=dp),    allocatable :: d2(:,:)     ! its derivative
    real (kind=dp),    allocatable :: wr2(:)      ! weight * r^2
    real (kind=dp),    allocatable :: ds(:)       ! wr2 * m/sin(theta)
    real (kind=dp),    allocatable :: dss(:)      ! m^2/sin^2(theta)
    real (kind=dp),    allocatable :: kr1(:)      ! 1/(kr)
    complex (kind=dp), allocatable :: mkr1(:)     ! 1/(mkr)
    complex (kind=dp), allocatable :: Q(:,:,:)    ! Q and RgQ

    ci     = dcmplx(0d0,1d0)
    nmax   = s%nmax
    ngauss = s%ngauss
    n0     = max(m,1)         ! the lowest order n
    nm     = nmax-n0+1        ! the number of orders

    allocate(an(nmax),norm(nmax),dv1(nmax),dv2(nmax))
    allocate(d1(ngauss,nmax),d2(ngauss,nmax))
    allocate(wr2(ngauss),ds(ngauss),dss(ngauss),kr1(ngauss),mkr1(ngauss))
    allocate(Q(2*nm,2*nm,2))

    do n=1,nmax
       an(n)   = real(n*(n+1),dp)
       norm(n) = sqrt( real(2*n+1,dp) / real(n*(n+1),dp) )
    enddo

    ! The angular functions.  They are computed for -x, the points in the
    ! other hemisphere, and brought to this one with the proper sign.
    do i=1,ngauss
       call wigner_d0m(-s%x(i),nmax,m,dv1,dv2)
       sgn = 1d0
       do n=1,nmax
          sgn     = -sgn
          d1(i,n) =  sgn*dv1(n)
          d2(i,n) = -sgn*dv2(n)
       enddo
    enddo

    do i=1,ngauss
       wr2(i)  = s%w(i) * s%r2(i)
       ds(i)   = wr2(i) * m / sqrt(1d0-s%x(i)**2)
       dss(i)  = m**2 / (1d0-s%x(i)**2)
       kr1(i)  = 1d0 / (s%wvno*sqrt(s%r2(i)))
       mkr1(i) = kr1(i) / s%mref
    enddo

    ! ----------------------------------------------------------------------
    ! The matrices Q and RgQ
    ! ----------------------------------------------------------------------
    kk  = s%wvno**2
    kkm = s%wvno**2 * s%mref
    do n2=n0,nmax
       do n1=n0,nmax
          an1 = an(n1)
          an2 = an(n2)
          A   = 0d0
          do i=1,ngauss
             a11 = d1(i,n1)*d1(i,n2)
             a12 = d1(i,n1)*d2(i,n2)
             a21 = d2(i,n1)*d1(i,n2)
             a22 = d2(i,n1)*d2(i,n2)
             ! The radial functions outside the particle, and inside
             f(1)  = dcmplx(s%j (i,n1),s%y (i,n1));  f(2)  = s%j (i,n1)
             df(1) = dcmplx(s%dj(i,n1),s%dy(i,n1));  df(2) = s%dj(i,n1)
             jm2   = s%jm (i,n2)
             djm2  = s%djm(i,n2)
             ! Because of the mirror symmetry, the integrals over the full
             ! surface are twice the ones over a hemisphere, or zero.
             if (mod(n1+n2,2) .eq. 0) then
                f1 = wr2(i) * (a11*dss(i)+a22)
                f2 = wr2(i) * s%dr(i)
                A(1,2,:) = A(1,2,:) + f1*jm2 *df + f2*an1*a12 * kr1(i) *jm2*f
                A(2,1,:) = A(2,1,:) + f1*djm2*f  + f2*an2*a21 * mkr1(i)*jm2*f
             else if (m .gt. 0) then
                e1 = ds(i) * (a12+a21)
                e2 = ds(i) * s%dr(i) * a11
                A(1,1,:) = A(1,1,:) + e1*jm2 *f
                A(2,2,:) = A(2,2,:) + e1*djm2*df + e2*an1 * kr1(i) *djm2*f &
                     &                           + e2*an2 * mkr1(i)*jm2 *df
             endif
          enddo
          A  = A * norm(n1)*norm(n2)
          k1 = n1-n0+1
          k2 = n2-n0+1
          do iq=1,2
             J11 = -A(1,1,iq);  J12 = -ci*A(1,2,iq)
             J22 = -A(2,2,iq);  J21 =  ci*A(2,1,iq)
             Q(k1   ,k2   ,iq) = kkm*J21 + kk*J12
             Q(k1   ,k2+nm,iq) = kkm*J11 + kk*J22
             Q(k1+nm,k2   ,iq) = kkm*J22 + kk*J11
             Q(k1+nm,k2+nm,iq) = kkm*J12 + kk*J21
          enddo
       enddo
    enddo

    ! ----------------------------------------------------------------------
    ! T = -RgQ Q^(-1)
    ! ----------------------------------------------------------------------
    ! We solve the equations T Q = -RgQ for T.  This is far more accurate
    ! than computing the inverse of Q first, because Q is ill-conditioned.
    if (allocated(Tm)) deallocate(Tm)
    allocate(Tm(2*nm,2*nm))
    Tm = -Q(:,:,2)
    call solve_linear(2*nm,Q(:,:,1),Tm)

    deallocate(an,norm,dv1,dv2,d1,d2,wr2,ds,dss,kr1,mkr1,Q)
  end subroutine tmatrix_one_m

  subroutine solve_linear(n,A,B)
    ! ----------------------------------------------------------------------
    ! Solve the linear equations X A = B for the matrix X, where A, B and
    ! X are complex NxN matrices.  On return, B contains the solution X,
    ! and A is destroyed.
    !
    ! This is Gaussian elimination with partial pivoting.  Since X stands
    ! to the left of A, we work with the columns of the matrices, where
    ! the textbook version for A X = B works with the rows.
    ! ----------------------------------------------------------------------
    integer           :: n,j,k,jp
    complex (kind=dp) :: A(n,n),B(n,n),col(n),fac

    ! Bring A into lower triangular form, and treat B in the same way
    do k=1,n
       ! Use the column with the largest element in row k
       jp = k-1 + maxloc(abs(A(k,k:n)),1)
       if (jp .ne. k) then
          col = A(:,k);  A(:,k) = A(:,jp);  A(:,jp) = col
          col = B(:,k);  B(:,k) = B(:,jp);  B(:,jp) = col
       endif
       do j=k+1,n
          fac        = A(k,j) / A(k,k)
          A(k+1:n,j) = A(k+1:n,j) - fac*A(k+1:n,k)
          B(:,j)     = B(:,j)     - fac*B(:,k)
       enddo
    enddo
    ! Solve X A = B for the triangular matrix A, from the last column
    do k=n,1,-1
       do j=k+1,n
          B(:,k) = B(:,k) - A(j,k)*B(:,j)
       enddo
       B(:,k) = B(:,k) / A(k,k)
    enddo
  end subroutine solve_linear

  subroutine wigner_d0m(x,nmax,m,dv1,dv2)
    ! ----------------------------------------------------------------------
    ! The Wigner functions dv1(n) = d^n_0m(theta) and their derivatives
    ! dv2(n) = d/dtheta d^n_0m(theta), for n=1...nmax and x=cos(theta).
    ! Upward recursion in n, starting at n=m.
    ! ----------------------------------------------------------------------
    integer        :: nmax,m,n,i
    real (kind=dp) :: x,dv1(nmax),dv2(nmax)
    real (kind=dp) :: qs,d1,d2,d3,qn,qn1,qn2,qnm,qnm1,qmm

    dv1 = 0d0
    dv2 = 0d0
    qs  = sqrt(1d0-x*x)
    if (m .eq. 0) then
       ! These are the Legendre polynomials
       d1 = 1d0
       d2 = x
       do n=1,nmax
          qn  = real(n,dp)
          qn1 = real(n+1,dp)
          qn2 = real(2*n+1,dp)
          d3  = (qn2*x*d2 - qn*d1) / qn1
          dv1(n) = d2
          dv2(n) = (qn1*qn/qn2) * (-d1+d3) / qs
          d1  = d2
          d2  = d3
       enddo
    else
       qmm = real(m*m,dp)
       d1  = 0d0
       d2  = 1d0
       do i=1,m
          d2 = d2 * sqrt(real(2*i-1,dp)/real(2*i,dp)) * qs
       enddo
       do n=m,nmax
          qn   = real(n,dp)
          qn1  = real(n+1,dp)
          qn2  = real(2*n+1,dp)
          qnm  = sqrt(qn*qn-qmm)
          qnm1 = sqrt(qn1*qn1-qmm)
          d3   = (qn2*x*d2 - qnm*d1) / qnm1
          dv1(n) = d2
          dv2(n) = (-qn1*qnm*d1 + qn*qnm1*d3) / (qn2*qs)
          d1   = d2
          d2   = d3
       enddo
    endif
  end subroutine wigner_d0m

  subroutine bessel_j(x,nmax,nextra,j,dj)
    ! ----------------------------------------------------------------------
    ! Spherical Bessel functions of the first kind j(n) = j_n(x), and
    ! the functions dj(n) = [x j_n(x)]'/x, for n=1...nmax and complex x.
    ! We compute the ratios z_n = j_n/j_(n-1) by downward recursion, which
    ! is stable, starting NEXTRA orders above nmax.
    ! ----------------------------------------------------------------------
    integer           :: nmax,nextra,n,l
    complex (kind=dp) :: x,j(nmax),dj(nmax)
    complex (kind=dp) :: x1,j0
    complex (kind=dp), allocatable :: z(:)

    l = nmax+nextra
    allocate(z(l))
    x1   = 1d0/x
    z(l) = x / real(2*l+1,dp)
    do n=l-1,1,-1
       z(n) = 1d0 / ( real(2*n+1,dp)*x1 - z(n+1) )
    enddo
    j0    = cos(x)*x1 / (x1-z(1))
    j(1)  = j0*z(1)
    dj(1) = j0 - j(1)*x1
    do n=2,nmax
       j(n)  = j(n-1)*z(n)
       dj(n) = j(n-1) - real(n,dp)*j(n)*x1
    enddo
    deallocate(z)
  end subroutine bessel_j

  subroutine bessel_y(x,nmax,y,dy)
    ! ----------------------------------------------------------------------
    ! Spherical Bessel functions of the second kind y(n) = y_n(x), and
    ! the functions dy(n) = [x y_n(x)]'/x, for n=1...nmax and real x.
    ! Upward recursion, which is stable for these functions.
    ! ----------------------------------------------------------------------
    integer        :: nmax,n
    real (kind=dp) :: x,y(nmax),dy(nmax)
    real (kind=dp) :: c,s,x1

    c  = cos(x)
    s  = sin(x)
    x1 = 1d0/x
    y(1) = -c*x1**2 - s*x1
    y(2) = (-3d0*x1**3+x1)*c - 3d0*x1**2*s
    do n=2,nmax-1
       y(n+1) = real(2*n+1,dp)*x1*y(n) - y(n-1)
    enddo
    dy(1) = -x1*(c+y(1))
    do n=2,nmax
       dy(n) = y(n-1) - real(n,dp)*x1*y(n)
    enddo
  end subroutine bessel_y

end module TMatrix
