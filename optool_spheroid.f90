!!! **** Opacities of randomly oriented spheroids

subroutine spheroid(rad,lam,m,ba,cext,csca,F11,F12,F22,F33,F34,F44,nang)
  ! ----------------------------------------------------------------------
  ! Cross sections and scattering matrix of a randomly oriented spheroid.
  !
  ! INPUT
  !   rad        Radius of the sphere with the same volume, in microns
  !   lam        Wavelength, in microns
  !   m          Complex refractive index, with positive imaginary part
  !   ba         Axis ratio b/a, where a is the symmetry axis of the grain.
  !              ba>1 is an oblate (flattened) spheroid, ba<1 a prolate
  !              (elongated) one, and ba=1 is a sphere.
  !   nang       Number of scattering angles
  !
  ! OUTPUT
  !   cext,csca  Extinction and scattering cross section, in micron^2
  !   F11...F44  The elements of the scattering matrix, normalized and
  !              with the sign conventions used elsewhere in optool
  !
  ! METHOD
  !   Depending on the size parameter x = 2 pi rad/lam, one of three
  !   methods is used.
  !
  !   1. x|m| < 0.01:  The grain is a dipole, and everything follows from
  !      the polarizabilities along its axes.  This is exact for x -> 0.
  !   2. x < xlim_sph: The T-matrix method, which is exact.
  !   3. Otherwise, and also if the T-matrix method does not converge:
  !      An approximation based on the sphere with the same volume, see
  !      spheroid_large.
  ! ----------------------------------------------------------------------
  use Defs, only: dp,pi,xlim_sph
  implicit none
  integer           :: nang
  real (kind=dp)    :: rad,lam,ba,cext,csca
  real (kind=dp)    :: F11(nang),F12(nang),F22(nang),F33(nang),F34(nang),F44(nang)
  complex (kind=dp) :: m
  real (kind=dp)    :: x
  logical           :: converged

  ! When the T-matrix method fails for one grain, it will also fail for
  ! all larger grains at the same wavelength.  We remember the failure,
  ! in order not to waste time trying.  ComputePart loops over grain sizes
  ! at a fixed wavelength, inside a single thread.
  real (kind=dp), save :: lam_failed = -1d0, x_failed = 0d0
  !$OMP threadprivate(lam_failed,x_failed)

  x = 2d0*pi*rad/lam
  if (abs(ba-1d0) .lt. 1d-6) then
     ! This is a sphere
     call spheroid_large(rad,lam,m,1d0,cext,csca,F11,F12,F22,F33,F34,F44,nang)
  else if (x*abs(m) .lt. 1d-2) then
     call spheroid_small(rad,lam,m,ba,cext,csca,F11,F12,F22,F33,F34,F44,nang)
  else
     converged = .false.
     if ( (x .lt. xlim_sph) .and. .not. ((lam .eq. lam_failed) .and. (x .ge. x_failed)) ) then
        call spheroid_tmatrix(rad,lam,m,ba,cext,csca,F11,F12,F22,F33,F34,F44,nang,converged)
        if (.not. converged) then
           lam_failed = lam; x_failed = x
        endif
     endif
     if (.not. converged) then
        call spheroid_large(rad,lam,m,ba,cext,csca,F11,F12,F22,F33,F34,F44,nang)
     endif
  endif

  call normalize_forward_peak(F11,F22,F33,F44,nang)
end subroutine spheroid

subroutine spheroid_small(rad,lam,m,ba,cext,csca,F11,F12,F22,F33,F34,F44,nang)
  ! ----------------------------------------------------------------------
  ! A spheroid that is much smaller than the wavelength, inside and
  ! outside the grain.  Arguments are the same as for subroutine spheroid.
  !
  ! The grain is a dipole with different polarizabilities along the
  ! symmetry axis and perpendicular to it.  Per unit volume, these are
  !
  !     alpha_j = (eps-1) / (1 + L_j (eps-1))          j = a,b
  !
  ! with eps = m^2 and the depolarization factors L_j (Bohren & Huffman
  ! 1998, section 5.3).  Absorption is given by the mean polarizability,
  ! scattering by the mean of |alpha|^2.  For the scattering matrix we
  ! need the orientation average of products of two components of the
  ! polarizability tensor.  With D = alpha_a - alpha_b, this average is
  !
  !     < alpha_ij alpha_kl^* > = A1 d_ij d_kl + A2 (d_ik d_jl + d_il d_jk)
  !
  !     A1 = |mean alpha|^2 - 2/45 |D|^2            A2 = |D|^2 / 15
  !
  ! where d_ij is the Kronecker delta.  A2 measures the anisotropy.  It
  ! depolarizes the scattered light, and makes F22 differ from F11.
  ! ----------------------------------------------------------------------
  use Defs, only: dp,pi
  implicit none
  integer           :: nang,j
  real (kind=dp)    :: rad,lam,ba,cext,csca
  real (kind=dp)    :: F11(nang),F12(nang),F22(nang),F33(nang),F34(nang),F44(nang)
  complex (kind=dp) :: m,eps,alpha_a,alpha_b
  real (kind=dp)    :: La,Lb,V,wvno,cabs,A1,A2,mu

  call spheroid_depolarization(ba,La,Lb)
  eps     = m**2
  alpha_a = (eps-1d0) / (1d0+La*(eps-1d0))
  alpha_b = (eps-1d0) / (1d0+Lb*(eps-1d0))

  V    = 4d0*pi*rad**3/3d0
  wvno = 2d0*pi/lam
  cabs = wvno*V * aimag(alpha_a+2d0*alpha_b)/3d0
  csca = wvno**4*V**2/(6d0*pi) * (abs(alpha_a)**2+2d0*abs(alpha_b)**2)/3d0
  cext = cabs+csca

  A2 = abs(alpha_a-alpha_b)**2 / 15d0
  A1 = abs((alpha_a+2d0*alpha_b)/3d0)**2 - 2d0*A2/3d0
  do j=1,nang
     mu     = cos( (real(j)-0.5d0)/real(nang)*pi )
     F11(j) =  0.75d0 * ((A1+A2)*(1d0+mu**2) + 4d0*A2) / (A1+4d0*A2)
     F12(j) = -0.75d0 *  (A1+A2)*(1d0-mu**2)           / (A1+4d0*A2)
     F22(j) =  0.75d0 *  (A1+A2)*(1d0+mu**2)           / (A1+4d0*A2)
     F33(j) =  1.50d0 *  (A1+A2)*mu                    / (A1+4d0*A2)
     F44(j) =  1.50d0 *  (A1-A2)*mu                    / (A1+4d0*A2)
     F34(j) =  0d0
  enddo
end subroutine spheroid_small

subroutine spheroid_tmatrix(rad,lam,m,ba,cext,csca,F11,F12,F22,F33,F34,F44,nang,converged)
  ! ----------------------------------------------------------------------
  ! A spheroid of a size comparable to the wavelength, with the T-matrix
  ! method.  Arguments are the same as for subroutine spheroid, plus
  !
  !   converged  Is the result usable?  If not, the other output
  !              arguments are not defined.
  !
  ! The T-matrix is computed with the code of M. I. Mishchenko, in the
  ! file optool_tmatrix.f (Mishchenko & Travis 1998, JQSRT 60, 309).  That
  ! code also provides the cross sections for random orientation.  The
  ! scattering matrix is computed from the T-matrix by our own routine
  ! tmatrix_scattering_matrix.
  !
  ! The solution does not converge if the grain is too large, too
  ! aspherical, or if the refractive index is too large.  For example,
  ! for b/a=1.4 it works up to x=50 for m=1.7, and up to x=20 for m=3.7.
  ! For b/a=3 and b/a=1/3, the limits are about x=12 and x=5.
  ! ----------------------------------------------------------------------
  use Defs, only: dp,pi
  implicit none
  integer           :: nang
  real (kind=dp)    :: rad,lam,ba,cext,csca
  real (kind=dp)    :: F11(nang),F12(nang),F22(nang),F33(nang),F34(nang),F44(nang)
  complex (kind=dp) :: m
  logical           :: converged

  integer           :: nmax,ierr,im,n,nn
  real (kind=dp)    :: qext,qsca,wvno
  complex (kind=dp), allocatable :: T(:,:,:,:)

  ! The T-matrix, as it is stored by the code in optool_tmatrix.f
  integer           :: NPN1,NPNG1,NPNG2,NPN2,NPL,NPN3,NPN4,NPN5,NPN6
  include 'optool_tmatrix.par'
  real (kind=4)     :: RT11(NPN6,NPN4,NPN4),RT12(NPN6,NPN4,NPN4)
  real (kind=4)     :: RT21(NPN6,NPN4,NPN4),RT22(NPN6,NPN4,NPN4)
  real (kind=4)     :: IT11(NPN6,NPN4,NPN4),IT12(NPN6,NPN4,NPN4)
  real (kind=4)     :: IT21(NPN6,NPN4,NPN4),IT22(NPN6,NPN4,NPN4)
  common /TMAT/ RT11,RT12,RT21,RT22,IT11,IT12,IT21,IT22

  converged = .false.

  ! The T-matrix code is not thread-safe, so only one thread at a time
  ! can use it.  We make our own copy of the T-matrix before we leave.
  !$OMP critical (tmatrix)
  ! The arguments are: size, 1=size is radius of the sphere with equal
  ! volume, wavelength, refractive index, axis ratio, -1=spheroid, the
  ! requested accuracy, and the factor for the number of quadrature
  ! points recommended for compact particles.
  call CALCTMAT(rad,1d0,lam,real(m),aimag(m),ba,-1,1d-3,2,nmax,qext,qsca,ierr)
  if (ierr .eq. 0) then
     allocate(T(4,0:nmax,nmax,nmax))
     T = 0d0
     do nn=1,nmax
        do n=1,nmax
           do im=0,min(n,nn)
              T(1,im,n,nn) = dcmplx(RT11(im+1,n,nn),IT11(im+1,n,nn))
              T(2,im,n,nn) = dcmplx(RT12(im+1,n,nn),IT12(im+1,n,nn))
              T(3,im,n,nn) = dcmplx(RT21(im+1,n,nn),IT21(im+1,n,nn))
              T(4,im,n,nn) = dcmplx(RT22(im+1,n,nn),IT22(im+1,n,nn))
           enddo
        enddo
     enddo
  endif
  !$OMP end critical (tmatrix)
  if (ierr .ne. 0) return

  cext = -lam**2/(2d0*pi) * qext
  csca =  lam**2/(2d0*pi) * qsca
  ! A solution that is not converged usually shows up with cross sections
  ! that are not possible.  The margin allows for the limited accuracy in
  ! the case of no absorption at all.
  if ( (csca .gt. 0d0) .and. (csca .le. 1.02d0*cext) ) then
     converged = .true.
     wvno = 2d0*pi/lam
     call tmatrix_scattering_matrix(nmax,T,wvno,F11,F12,F22,F33,F34,F44,nang)
     F11 = F11*4d0*pi/csca; F12 = F12*4d0*pi/csca; F22 = F22*4d0*pi/csca
     F33 = F33*4d0*pi/csca; F34 = F34*4d0*pi/csca; F44 = F44*4d0*pi/csca
  endif
  deallocate(T)
end subroutine spheroid_tmatrix

subroutine spheroid_large(rad,lam,m,ba,cext,csca,F11,F12,F22,F33,F34,F44,nang)
  ! ----------------------------------------------------------------------
  ! A spheroid for which the T-matrix method cannot be used.  Arguments
  ! are the same as for subroutine spheroid.
  !
  ! This is an approximation: Mie theory for the sphere with the same
  ! volume, with a correction that depends on the size parameter x.
  !
  ! x > 1:  A randomly oriented convex grain blocks, on average, one
  !    quarter of its surface area.  This is more than what the sphere
  !    with the same volume blocks, so we scale the scattering cross
  !    section with the ratio of the surface areas.  Absorption is scaled
  !    in the same way if the grain is opaque.  A transparent grain
  !    absorbs in proportion to its volume, with no correction needed.
  !    Compared to T-matrix results for 10<x<25, this is good to a few
  !    percent, where the sphere alone is off by up to 10% for b/a=2.
  !
  ! x < 1:  This only happens for very large refractive indices.  We use
  !    a sphere with a refractive index chosen such that it has the
  !    polarizability of the spheroid, see spheroid_equivalent_sphere.
  ! ----------------------------------------------------------------------
  use Defs, only: dp,pi
  implicit none
  integer           :: nang
  real (kind=dp)    :: rad,lam,ba,cext,csca
  real (kind=dp)    :: F11(nang),F12(nang),F22(nang),F33(nang),F34(nang),F44(nang)
  complex (kind=dp) :: m,msphere
  real (kind=dp)    :: x,lmie,e1mie,e2mie,cabs,area,opaque

  x = 2d0*pi*rad/lam
  if (x .lt. 1d0) then
     call spheroid_equivalent_sphere(ba,m,msphere)
     area = 1d0
  else
     msphere = m
     call spheroid_surface_area(ba,area)
  endif

  e1mie = real(msphere); e2mie = aimag(msphere)
  ! Like in the DHS code, limit the size parameter in the Mie computation
  lmie  = max(lam,rad/5000d0)
  call MeerhoffMie(rad,lmie,e1mie,e2mie,csca,cext,F11,F12,F33,F34,nang)
  F34 = - F34   ! Flip sign to make sure we follow BH convention
  F22 = F11; F44 = F33

  ! The fraction of the light entering the grain that is absorbed on
  ! the way through the center.  It is 1 for an opaque grain.
  opaque = 1d0 - exp(-4d0*x*aimag(m))
  cabs   = (cext-csca) * (1d0 + (area-1d0)*opaque)
  csca   = csca * area
  cext   = cabs + csca
end subroutine spheroid_large

subroutine spheroid_equivalent_sphere(ba,m,msphere)
  ! ----------------------------------------------------------------------
  ! Compute the refractive index MSPHERE of a sphere that has the same
  ! polarizability as randomly oriented spheroids with refractive index M
  ! and axis ratio BA.
  !
  ! The orientation-averaged polarizability per unit volume of a small
  ! spheroid is, with eps = m^2 (Bohren & Huffman 1998, section 5.3)
  !
  !     A = 1/3 * sum_j (eps-1) / (1 + L_j (eps-1))       j = a,b,b
  !
  ! A sphere with dielectric function eps' has A = 3 (eps'-1)/(eps'+2).
  ! Setting the two equal and solving for eps' gives
  !
  !     eps' = (3 + 2A) / (3 - A)
  ! ----------------------------------------------------------------------
  use Defs, only: dp
  implicit none
  real (kind=dp)    :: ba,La,Lb
  complex (kind=dp) :: m,msphere,eps,A

  call spheroid_depolarization(ba,La,Lb)
  eps     = m**2
  A       = ( (eps-1d0) / (1d0+La*(eps-1d0)) + 2d0*(eps-1d0) / (1d0+Lb*(eps-1d0)) ) / 3d0
  msphere = sqrt( (3d0+2d0*A) / (3d0-A) )
  if (aimag(msphere) .lt. 0d0) msphere = -msphere
end subroutine spheroid_equivalent_sphere

subroutine spheroid_surface_area(ba,area)
  ! ----------------------------------------------------------------------
  ! Surface area of a spheroid with axis ratio BA = b/a, in units of the
  ! surface area of the sphere with the same volume.  For that sphere
  ! with radius 1, the semi-axes are a = ba^(-2/3) and b = ba^(1/3).
  ! e is the eccentricity.
  ! ----------------------------------------------------------------------
  use Defs, only: dp
  implicit none
  real (kind=dp) :: ba,area,e,b

  b    = ba**(1d0/3d0)
  area = 1d0   ! correct to order e^4, for nearly spherical grains
  if (ba .gt. 1d0) then
     e = sqrt(1d0-1d0/ba**2)
     if (e**2 .gt. 1d-5) area = 0.5d0*b**2 * (1d0 + (1d0-e**2)/e * atanh(e))
  else
     e = sqrt(1d0-ba**2)
     if (e**2 .gt. 1d-5) area = 0.5d0*b**2 * (1d0 + asin(e)/(ba*e))
  endif
end subroutine spheroid_surface_area

subroutine spheroid_depolarization(ba,La,Lb)
  ! ----------------------------------------------------------------------
  ! Depolarization factors of a spheroid with axis ratio BA = b/a.
  ! LA is the factor along the symmetry axis a, LB the one along each of
  ! the two axes b. They obey La + 2 Lb = 1.  See Bohren & Huffman (1998),
  ! section 5.3; e is the eccentricity.
  ! ----------------------------------------------------------------------
  use Defs, only: dp
  implicit none
  real (kind=dp) :: ba,La,Lb,e

  if (ba .gt. 1d0) then
     ! Oblate, the symmetry axis is the short one
     e  = sqrt(1d0-1d0/ba**2)
     La = 1d0/3d0 + 2d0*e**2/15d0
     if (e**2 .gt. 1d-5) La = (1d0 - sqrt(1d0-e**2)/e * asin(e)) / e**2
  else
     ! Prolate, the symmetry axis is the long one
     e  = sqrt(1d0-ba**2)
     La = 1d0/3d0 - 2d0*e**2/15d0
     if (e**2 .gt. 1d-5) La = (1d0-e**2)/e**2 * (log((1d0+e)/(1d0-e))/(2d0*e) - 1d0)
  endif
  ! For nearly spherical grains, the series expansion around e=0 set
  ! above is used, because the full expressions lose all their digits.
  Lb = (1d0-La)/2d0
end subroutine spheroid_depolarization

subroutine normalize_forward_peak(F11,F22,F33,F44,nang)
  ! ----------------------------------------------------------------------
  ! Make sure that the scattering matrix is properly normalized, by
  ! adjusting the forward peak.  The light we add or remove is forward
  ! scattered.  In the forward direction, F11=F22=F33=F44 and F12=F34=0,
  ! so the same correction goes into all four diagonal elements.
  ! This is the same procedure that ComputePart applies to DHS and Mie.
  ! ----------------------------------------------------------------------
  use Defs, only: dp,pi
  implicit none
  integer        :: nang,j
  real (kind=dp) :: F11(nang),F22(nang),F33(nang),F44(nang)
  real (kind=dp) :: tot,tot2

  tot = 0d0; tot2 = 0d0
  do j=1,nang
     ! This integration assumes that the grid is regular (linear)
     tot  = tot  + F11(j)*sin(pi*(real(j)-0.5d0)/real(nang))
     tot2 = tot2 +        sin(pi*(real(j)-0.5d0)/real(nang))
  enddo
  tot = (tot2-tot)/sin(pi*(0.5d0)/real(nang))
  if (F11(1)+tot .gt. 0d0) then
     F11(1) = F11(1) + tot; F22(1) = F22(1) + tot
     F33(1) = F33(1) + tot; F44(1) = F44(1) + tot
  else
     F11(1) = 0d0; F22(1) = 0d0
     F33(1) = 0d0; F44(1) = 0d0
  endif
end subroutine normalize_forward_peak

!!! **** From the T-matrix to the scattering matrix for random orientation

subroutine tmatrix_scattering_matrix(nmax,T,wvno,Z11,Z12,Z22,Z33,Z34,Z44,nang)
  ! ----------------------------------------------------------------------
  ! Scattering matrix of a randomly oriented particle with rotational
  ! and mirror symmetry (like a spheroid), computed from its T-matrix.
  !
  ! INPUT
  !   nmax       Largest order n in the T-matrix
  !   T          T(i,m,n,n'), the T-matrix in the frame of the particle,
  !              where the z-axis is the symmetry axis.  The index i=1,2,3,4
  !              stands for T11,T12,T21,T22; m runs from 0 to nmax.
  !              Definition as in Mishchenko (2000), Appl. Opt. 39, 1026.
  !   wvno       Wavenumber 2 pi/lambda
  !   nang       Number of scattering angles, the grid is the one used
  !              everywhere in optool, theta_j = (j-1/2) pi/nang.
  !
  ! OUTPUT
  !   Z11...Z44  The non-zero elements of the scattering matrix.  Z11 is
  !              the differential scattering cross section, the integral
  !              over all directions is the scattering cross section.
  !
  ! METHOD
  !   The amplitude matrix S of a particle in a fixed orientation is a sum
  !   over the T-matrix, with Wigner d-functions of the directions of the
  !   incoming and the scattered light (Mishchenko 2000).  We use circular
  !   instead of linear polarization, with the amplitudes
  !
  !     G_pq = S_vv + i p S_hv - i q S_vh + p q S_hh          p,q = +1,-1
  !
  !   where v and h are the directions in and perpendicular to the
  !   scattering plane.  With T^pq = T11 - p T21 - q T12 + p q T22, the sum
  !   then takes the form
  !
  !                 1  --
  !     G_pq(R0) = --- >  c_nn' T^pq_mnn' D^n*_{m,-p}(R) D^n'_{m,-q}(R0)
  !                 k  --
  !                  n,n',m
  !
  !     c_nn' = i^(n'-n-1) sqrt((2n+1)(2n'+1))
  !
  !   The Wigner D-functions depend on the rotations R0 and R that turn
  !   the particle frame into a frame with the z-axis along the incoming
  !   and the scattered light, respectively, and with the x-axis in the
  !   scattering plane.  R is R0, followed by a rotation by the scattering
  !   angle theta: D^n(R) = D^n(R0) d^n(theta).  This is why circular
  !   polarization is used: the functions for both directions are now
  !   taken at the same rotation R0 = (phi0,theta0,gamma0), and averaging
  !   over all orientations of the particle means averaging over R0:
  !
  !   - Nothing depends on phi0, because of the rotational symmetry.
  !   - gamma0 only shows up in a factor exp(i M gamma0).  The average of
  !     a product G_pq G_p'q'^* keeps the terms with equal M, and we get
  !
  !                            1  --
  !       < G_pq G_p'q'^* > = --- >  < W^pq_M W^p'q'_M^* >
  !                           k^2 --
  !                                M
  !                    --
  !       W^pq_M    =  >  d^n_{M-q,-p}(theta) E^pq_{n,M-q}(theta0)
  !                    --
  !                     n
  !                    --
  !       E^pq_n,mu =  >  c_nn' T^pq_mnn' d^n_{m,mu}(theta0) d^n'_{m,-q}(theta0)
  !                    --
  !                   n',m
  !
  !   - The remaining average over theta0, the angle between the incoming
  !     light and the symmetry axis, is a Gauss-Legendre quadrature.  It
  !     is exact, since the integrand is a polynomial in cos(theta0).
  !     Because of the mirror symmetry, one hemisphere is sufficient.
  !
  !   Analytical averaging over orientations was introduced by Mishchenko
  !   (1991), J. Opt. Soc. Am. A 8, 871, who goes one step further and
  !   derives the coefficients of an expansion of the scattering matrix.
  !   The version here is simpler, and has been verified against direct
  !   numerical averaging over orientations.
  ! ----------------------------------------------------------------------
  use Defs, only: dp,pi
  implicit none
  integer           :: nmax,nang
  complex (kind=dp) :: T(4,0:nmax,nmax,nmax)
  real (kind=dp)    :: wvno
  real (kind=dp)    :: Z11(nang),Z12(nang),Z22(nang),Z33(nang),Z34(nang),Z44(nang)

  integer           :: n,nn,m,mu,j,ig,ng,ipq,jpq
  integer           :: p(4),q(4)       ! the four combinations of helicities
  real (kind=dp)    :: sgn
  complex (kind=dp) :: ci,s,Tpq,vv,vh,hv,hh
  complex (kind=dp) :: a(4,4)          ! from circular to linear polarization
  real (kind=dp),    allocatable :: xg(:),wg(:)  ! Gauss-Legendre nodes, weights
  real (kind=dp),    allocatable :: d(:)         ! d^n_{m,mu} for all n
  real (kind=dp),    allocatable :: dth(:,:,:)   ! d^n_{mu,-1}(theta_j)
  real (kind=dp),    allocatable :: d0(:,:,:)    ! d^n_{m,mu}(theta0)
  complex (kind=dp), allocatable :: c(:,:),Sm(:),E(:,:,:),W(:,:)
  complex (kind=dp), allocatable :: GG(:,:,:)    ! < G_pq G_p'q'^* >

  ci = dcmplx(0d0,1d0)
  p  = (/ 1, 1,-1,-1 /)
  q  = (/ 1,-1, 1,-1 /)

  ng = 2*nmax+2    ! number of quadrature points for theta0, an even number
  allocate(xg(ng),wg(ng),d(0:nmax))
  allocate(dth(nmax,-nmax:nmax,nang),d0(-nmax:nmax,-nmax:nmax,nmax))
  allocate(c(nmax,nmax),Sm(-nmax:nmax),E(nmax,-nmax:nmax,2),W(-nmax-1:nmax+1,4))
  allocate(GG(4,4,nang))

  do nn=1,nmax
     do n=1,nmax
        c(n,nn) = ci**(nn-n-1) * sqrt(real((2*n+1)*(2*nn+1),dp))
     enddo
  enddo

  ! The d-functions of the scattering angles
  do j=1,nang
     do mu=-nmax,nmax
        call wigner_d(mu,-1,nmax,cos((real(j)-0.5d0)/real(nang)*pi),d)
        dth(1:nmax,mu,j) = d(1:nmax)
     enddo
  enddo

  ! ----------------------------------------------------------------------
  ! Average over theta0
  ! ----------------------------------------------------------------------
  call gauss_legendre(-1d0,1d0,xg,wg,ng)
  GG = 0d0
  do ig=1,ng/2

     ! The d-functions of theta0. We compute them for m>=|mu|, the others
     ! follow from the symmetries.
     do m=0,nmax
        do mu=-m,m
           call wigner_d(m,mu,nmax,xg(ig),d)
           sgn = (-1d0)**(m-mu)
           d0( m, mu,1:nmax) =     d(1:nmax);  d0( mu, m,1:nmax) = sgn*d(1:nmax)
           d0(-mu,-m,1:nmax) =     d(1:nmax);  d0(-m,-mu,1:nmax) = sgn*d(1:nmax)
        enddo
     enddo

     ! The sums over n' and m.  T is stored for m>=0, for negative m
     ! we use T^pq_{-m} = T^{-p,-q}_m.  Only p=+1 is needed, see below.
     do ipq=1,2
        do n=1,nmax
           do m=-n,n
              s = 0d0
              do nn=max(1,abs(m)),nmax
                 if (m .ge. 0) then
                    Tpq = T(1, m,n,nn) - p(ipq)*T(3, m,n,nn) - q(ipq)*T(2, m,n,nn) + p(ipq)*q(ipq)*T(4, m,n,nn)
                 else
                    Tpq = T(1,-m,n,nn) + p(ipq)*T(3,-m,n,nn) + q(ipq)*T(2,-m,n,nn) + p(ipq)*q(ipq)*T(4,-m,n,nn)
                 endif
                 s = s + c(n,nn) * Tpq * d0(m,-q(ipq),nn)
              enddo
              Sm(m) = s
           enddo
           do mu=-n,n
              E(n,mu,ipq) = sum( d0(-n:n,mu,n) * Sm(-n:n) )
           enddo
        enddo
     enddo

     ! The sum over n for each scattering angle, and the sum over M.
     ! Flipping both helicities is the same as flipping the sign of M:
     ! W^{-p,-q}_{-M} = W^pq_M.  This gives us p=-1 from p=+1.
     do j=1,nang
        W = 0d0
        do ipq=1,2
           do mu=-nmax,nmax
              n = max(1,abs(mu))
              W(mu+q(ipq),ipq) = sum( dth(n:nmax,mu,j) * E(n:nmax,mu,ipq) )
           enddo
        enddo
        W(:,3) = W(nmax+1:-nmax-1:-1,2)
        W(:,4) = W(nmax+1:-nmax-1:-1,1)
        do jpq=1,4
           do ipq=1,jpq
              GG(ipq,jpq,j) = GG(ipq,jpq,j) + wg(ig) * sum( W(:,ipq)*conjg(W(:,jpq)) )
           enddo
        enddo
     enddo

  enddo
  GG = GG / wvno**2
  ! We have computed one half of GG, the other half is the conjugate
  do jpq=1,3
     do ipq=jpq+1,4
        GG(ipq,jpq,:) = conjg(GG(jpq,ipq,:))
     enddo
  enddo

  ! ----------------------------------------------------------------------
  ! Back to linear polarization, and to the scattering matrix
  ! ----------------------------------------------------------------------
  ! The amplitudes are S_vv = sum_pq a(1,pq) G_pq, and in the same way
  ! for S_vh, S_hv, and S_hh with a(2,pq), a(3,pq), and a(4,pq).
  do ipq=1,4
     a(1,ipq) =  0.25d0
     a(2,ipq) =  0.25d0*ci*q(ipq)
     a(3,ipq) = -0.25d0*ci*p(ipq)
     a(4,ipq) =  0.25d0*p(ipq)*q(ipq)
  enddo
  do j=1,nang
     Z11(j) = 0d0; Z12(j) = 0d0; Z22(j) = 0d0
     Z33(j) = 0d0; Z34(j) = 0d0; Z44(j) = 0d0
     do jpq=1,4
        do ipq=1,4
           ! The products of two amplitudes that contain < G_ipq G_jpq^* >
           vv = a(1,ipq)*conjg(a(1,jpq)) * GG(ipq,jpq,j)   ! in <|S_vv|^2>
           vh = a(2,ipq)*conjg(a(2,jpq)) * GG(ipq,jpq,j)   ! in <|S_vh|^2>
           hv = a(3,ipq)*conjg(a(3,jpq)) * GG(ipq,jpq,j)   ! in <|S_hv|^2>
           hh = a(4,ipq)*conjg(a(4,jpq)) * GG(ipq,jpq,j)   ! in <|S_hh|^2>
           Z11(j) = Z11(j) + 0.5d0*real(vv+vh+hv+hh)
           Z12(j) = Z12(j) + 0.5d0*real(vv-vh+hv-hh)
           Z22(j) = Z22(j) + 0.5d0*real(vv-vh-hv+hh)
           vv = a(1,ipq)*conjg(a(4,jpq)) * GG(ipq,jpq,j)   ! in <S_vv S_hh^*>
           vh = a(2,ipq)*conjg(a(3,jpq)) * GG(ipq,jpq,j)   ! in <S_vh S_hv^*>
           Z33(j) = Z33(j) + real(vv+vh)
           Z44(j) = Z44(j) + real(vv-vh)
           Z34(j) = Z34(j) + aimag(vv-vh)
        enddo
     enddo
  enddo

  deallocate(xg,wg,d,dth,d0,c,Sm,E,W,GG)
end subroutine tmatrix_scattering_matrix

subroutine wigner_d(m,mu,nmax,x,d)
  ! ----------------------------------------------------------------------
  ! The Wigner functions d^n_{m,mu}(theta) for n=0...nmax, with
  ! x=cos(theta).  They are zero for n < max(|m|,|mu|).  We start at this
  ! lowest n, where a closed expression exists, and use the recurrence
  ! relation in n, which is stable in the upward direction.
  ! See appendix B of Mishchenko, Travis & Lacis (2002), Scattering,
  ! Absorption, and Emission of Light by Small Particles.
  ! ----------------------------------------------------------------------
  use Defs, only: dp
  implicit none
  integer        :: m,mu,nmax,n,nmin
  real (kind=dp) :: x,d(0:nmax),rn,m2,mu2

  d    = 0d0
  nmin = max(abs(m),abs(mu))
  if (nmin .gt. nmax) return
  if (nmin .eq. 0) then
     ! These are the Legendre polynomials
     d(0) = 1d0
     if (nmax .ge. 1) d(1) = x
     nmin = 1
  else
     d(nmin) = exp( 0.5d0*( log_gamma(2d0*nmin+1d0) - log_gamma(abs(m-mu)+1d0) &
          &                 - log_gamma(abs(m+mu)+1d0) ) - nmin*log(2d0) ) &
          &    * sqrt(1d0-x)**abs(m-mu) * sqrt(1d0+x)**abs(m+mu)
     if ( (mu .lt. m) .and. (mod(m-mu,2) .ne. 0) ) d(nmin) = -d(nmin)
  endif
  m2 = real(m*m,dp); mu2 = real(mu*mu,dp)
  do n=nmin,nmax-1
     rn = real(n,dp)
     d(n+1) = ( (2d0*rn+1d0) * (rn*(rn+1d0)*x - m*mu) * d(n)             &
          &     - (rn+1d0) * sqrt(rn**2-m2) * sqrt(rn**2-mu2) * d(n-1) ) &
          &   / ( rn * sqrt((rn+1d0)**2-m2) * sqrt((rn+1d0)**2-mu2) )
  enddo
end subroutine wigner_d
