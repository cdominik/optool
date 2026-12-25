
!! **** IO units handling

module IOunits
#ifdef NO_F2003
  ! ----------------------------------------------------------------------
  ! IO unit numbers. 5,6,0 should work, but not defined in standard
  ! ----------------------------------------------------------------------
  integer :: stdi = 5
  integer :: stdo = 6
  integer :: stde = 0
#else
  ! ----------------------------------------------------------------------
  ! Use the 2003 standard intrinsic module, modern compilers have it
  ! ----------------------------------------------------------------------
  use, intrinsic :: iso_fortran_env, only : input_unit, output_unit, error_unit
  integer :: stdi = input_unit
  integer :: stdo = output_unit
  integer :: stde = error_unit
#endif
end module IOunits

!!! **** The Usage routine and the module for shared variables

subroutine usage()
  use IOunits
  write(stdo,'("")')
  write(stdo,'("===============================================================================")')
  write(stdo,'("optool - dust opacities from the command line")')
  write(stdo,'("         Dominik, Min, Tazaki 2021, https://ascl.net/2104.010, version 2.3")')
  write(stdo,'("")')
  write(stdo,'("-c                        List available materials")')
  write(stdo,'("-c KEY-or-FILE [Mfrac]    Add material with mass fraction. -c may be omitted")')
  write(stdo,'("-m KEY-or-FILE [Mfrac]    Add material with mass fraction in mantle")')
  write(stdo,'("-p POROSITY [PMANTLE]     Set porosity, possibly different for core and mantle")')
  write(stdo,'("-dhs [FMAX]               Maximum volume fraction of vacuum in DHS computation")')
  write(stdo,'("-mmf [A0 [DF-or-FILL]]    Use MMF with monomer size A0 and fractal dim or fill")')
  write(stdo,'("-spheroid B/A             Spheroids with axis ratio B/A, >1 oblate, <1 prolate")')
  write(stdo,'("-a AMIN [AMAX [SD [NA]]]  Grain size [micron] dist. SD=P (>PL) or M:S (>log-n)")')
  write(stdo,'("-l LMIN [LMAX [NLAM]]     Set up wavelength grid, NLAM=0: automatic   (microns)")')
  write(stdo,'("-a FILE; -l FILE          Read size distribution or lambda grid from a file")')
  write(stdo,'("-d [NSUB]                 Write NA files for specific grain sizes")')
  write(stdo,'("-s [NANG]                 Add scattering matrix for NANG angles to output")')
  write(stdo,'("-chop [NDEG]              Remove NDEG degrees from the forward-scattering peak")')
  write(stdo,'("-o [DIRECTORY]            Output to DIRECTORY instead of current working dir")')
  write(stdo,'("-radmc [LABEL]            Output as RADMC-3D input file")')
  write(stdo,'("-print [Var]              Output to STDOUT")')
  write(stdo,'("-h [OPT]; -man            Show this msg or help on -OPT; Show the full manual")')
  write(stdo,'("-q; -v; -err              Quiet or more verbose on STDOUT//exit code 1 on fail")')
  write(stdo,'("-xlim XLIM                Switch to Mie for speed at x=XLIM")')
  write(stdo,'("-update-data              Get the current list of keys for additional lnk data")')
  write(stdo,'("-update-data-force        Same, and get all downloaded lnk files again")')
  write(stdo,'("-list-data [PATTERN]      List the keys for additional lnk data")')
  write(stdo,'("===============================================================================")')
end subroutine usage

module Defs
  ! Module with constants and the basic data structures used in the program
  implicit none
  integer, public, parameter     :: dp = selected_real_kind(P=15)
  ! ----------------------------------------------------------------------
  ! Physics and math constants
  ! ----------------------------------------------------------------------
  real (kind=dp),public,parameter :: pi     = 3.1415926535897932384_dp
  real (kind=dp),public,parameter :: clight = 2.99792458d10
  ! ----------------------------------------------------------------------
  ! Some global switches
  ! ----------------------------------------------------------------------
  logical, public                :: blendonly = .false. ! only blend materials and write result out
  logical, public                :: split     = .false. ! split to many files
  logical, public                :: quiet     = .false. ! reduce output to STDOUT
  logical, public                :: verbose   = .false. ! additional output to STDOUT
  logical, public                :: debug     = .false. ! Additional info to STDOUT
  logical, public                :: stoperr   = .false. ! Stop means exit code 1 (default 0)
  logical, public                :: write_grd = .false. ! Write out the size distribution and wavelength grid
  logical                        :: mmfss     = .false. ! Force single scattering result if phase shift is too large
  ! ----------------------------------------------------------------------
  ! Lambda is shared, because multiple routines need it
  ! ----------------------------------------------------------------------
  real (kind=dp), allocatable    :: lam(:)     ! wavelength array
  integer                        :: nlam       ! nr of wavelength points
  logical                        :: autolam = .false. ! choose the grid automatically (nlam=0)
  ! ----------------------------------------------------------------------
  ! Number of angles to be considered
  ! ----------------------------------------------------------------------
  integer                        :: nang
  real (kind=dp)                 :: chopangle
  ! ----------------------------------------------------------------------
  ! Control for sparse scattering files
  ! ----------------------------------------------------------------------
  real (kind=dp)                 :: scatlammin(30),scatlammax(30) ! 30 should be plenty?
  integer                        :: nsparse=0 ! nr of lam intervals
  integer (kind=dp), allocatable :: iscatlam(:) ! flag for scatmat
  ! ----------------------------------------------------------------------
  ! Control tricks at large size parameters
  ! ----------------------------------------------------------------------
  real (kind=dp) :: xlim     = 1d8 ! size parameter to switch to Mie for speed
  real (kind=dp) :: xlim_dhs = 1d4 ! size parameter limit in DHS for stability
  real (kind=dp) :: xlim_sph = 1d1 ! size parameter limit for T-matrix with spheroids
  ! ----------------------------------------------------------------------
  ! Shape of spheroidal grains
  ! ----------------------------------------------------------------------
  real (kind=dp) :: sph_ba   = 1d0 ! axis ratio b/a, a is the symmetry axis
  ! ----------------------------------------------------------------------
  ! Material properties
  ! ----------------------------------------------------------------------
  integer         :: mat_nm        ! number of materials specified
  integer         :: mat_nmc       ! number of core materials specified
  integer         :: mat_nmm       ! number of mantle materials specified
  character*500   :: mat_loc(21)   ! either 'core' or 'mantle'
  character*500   :: mat_lnk(21)   ! the lnk key of file path
  logical         :: mat_cmd(21)   ! are n, k, and rho from the command line?
  real (kind=dp)  :: mat_rfn(21)   ! real refractive index if specified on command line
  real (kind=dp)  :: mat_rfk(21)   ! imag refractive index if specified on command line
  real (kind=dp)  :: mat_rho(21)   ! specific mass density of material
  real (kind=dp)  :: mat_mfr(21)   ! mass fraction of each component
  real (kind=dp), allocatable  :: mat_e1(:,:)  ! Real      part of refractive index
  real (kind=dp), allocatable  :: mat_e2(:,:)  ! Imaginary part of refractive index
  ! ----------------------------------------------------------------------
  ! Mueller matrix structure, records only non-zero elements of the matrix
  ! ----------------------------------------------------------------------
  type mueller
     real (kind=dp),allocatable :: F11(:),F12(:),F22(:),F33(:),F44(:),F34(:)
  end type mueller
  ! ----------------------------------------------------------------------
  ! The particle structure, contains particle and scattering properties
  ! ----------------------------------------------------------------------
  type particle
     real (kind=dp)              :: rv,rvmin,rvmax ! grain radius with min and max
     real (kind=dp)              :: rho            ! mass density in g.cm^-3
     real (kind=dp), allocatable :: Kabs(:),Ksca(:),Kext(:) ! Opacities
     real (kind=dp), allocatable :: g(:)           ! asymmetry parameter
     TYPE(MUELLER),  allocatable :: F(:)           ! Mueller matrix elements
     logical       , allocatable :: testscat(:)    ! Can we trust the scattering matrix?
     logical                     :: scat_ok        ! Are F11... and g_asym usable?
     real (kind=dp)              :: scat_ok_lmin   ! last lambda with bad scattering
  end type particle
  ! ----------------------------------------------------------------------
  ! The output directory and other strings
  ! ----------------------------------------------------------------------
  character*500                  :: outdir = ''    ! Output directory
  character*500                  :: sdfile = ''    ! Size distribution file
  character*500                  :: sdoutfile = '' ! Size distribution file
  character*500                  :: lamoutfile = ''! Wavelengths file
  character*500                  :: mixoutfile = ''! Mixed lnk file
  real (kind=dp)                 :: ameans_file(3) ! for size means from file
  character*3                    :: method         ! DHS, MMF, CDE, or SPH
  character*4                    :: sdkind         ! apow, lgnm, norm, or file
  character*1                    :: justnum = ' '  ! What to print to STDOUT
end module Defs

!!! **** Main program and ComputePart
program optool
  use Defs
  use IOunits
  use omp_lib
  implicit none
  integer         :: na              ! nr of sizes for size distribution
  real (kind=dp)  :: amin,amax       ! min and max size of grains
  real (kind=dp)  :: apow            ! power law index f(a) ~ a^(-apow)
  real (kind=dp)  :: amean,asig      ! mean and standard deviation for lognormal f(a)
  real (kind=dp)  :: fmax            ! maximum fraction of vaccum for DHS
  real (kind=dp)  :: pcore, pmantle  ! porosity for core and mantle
  logical         :: p_is_set        ! Porosity has been set
  integer         :: nmethod         ! number of method switches given

  real (kind=dp)  :: lmin,lmax,l1,l2 ! min and max wavelength

  logical         :: write_scatter   ! Should the scattering matrix be written?
  logical         :: for_radmc       ! Should the scattering matrix use RADME-3D convention?

  integer         :: nm              ! nr of grain materials
  integer         :: nmant           ! nr of mantle materials
  integer         :: it,il

  type(particle)  :: p
  integer         :: i,ndone         ! counter
  integer         :: im,ia           ! for material, radius
  character*1000  :: tmp,value       ! for processing args
  integer         :: islash          ! position of the slash in B/A
  real (kind=dp)  :: denom           ! the denominator A in B/A
  character*100   :: feature         ! for processing args

  ! String scanning functions, mostly used in argument checking
  logical         :: string_is_n_numbers

  ! Functions to test command line arguments
  logical         :: arg_is_present  ! functions to test arguments
  logical         :: arg_is_switch   ! functions to test arguments
  logical         :: arg_is_value    ! functions to test arguments
  logical         :: arg_is_number   ! functions to test arguments
  logical         :: arg_is_1_number ! functions to test arguments
  logical         :: arg_is_n_numbers! functions to test arguments
  logical         :: string_is_number! functions to test arguments
  logical         :: is_key_or_file  ! functions to test arguments
  logical         :: is_file         ! functions to test arguments
  logical         :: find_external_lnk ! function, look up external lnk key
  character*500   :: lnkfile         ! file path for an external lnk key
  logical         :: file_exists     ! return value

  ! Store and check for file names
  character*500   :: meanfile        ! file name for mean opacity output
  character*500   :: make_file_path  ! function
  character*50    :: radmclbl = ""   ! file label for RADMC-3D compatible
  character*50    :: label           ! for use in file names

  ! Temporary storage vaiables
  character*500   :: dumc            ! temporary storage
  real (kind=dp)  :: dum             ! temporary storage
  logical         :: duml            ! temporary storage
  real (kind=dp), allocatable :: e1d(:),e2d(:)

  ! Variables for splitting size range
  real (kind=dp)  :: asplit,afact,afsub,amaxsplit,aminsplit
  integer         :: nsubgrains = 5,nsub

  ! MMF implementation
  real(kind=dp)   :: mmf_a0,mmf_struct,mmf_kf

  ! Variables for fine-tuning the -pring mechaanism
  integer iop,icp
  real (kind=dp) justnum_angle

  ! ----------------------------------------------------------------------
  ! Defaults values for parameters and switches
  ! ----------------------------------------------------------------------
  amin           = 0.05_dp    ! micrometer
  amax           = 3000._dp   ! micrometer
  apow           = 3.50_dp    ! a minus sign will be added internally
  amean          = 0.         ! a0 in micrometer for log-normal distribution
  asig           = 0.         ! Sigma, not units, for log-normal distribution
  na             = 0          ! will be computed to 10 per decade
  sdkind         = 'apow'     ! size distribution method

  lmin           = 0.05_dp    ! micrometer
  lmax           = 10000.0_dp ! micrometer
  nlam           = 300        ! size of wavelengths grid

  nang           = 180        ! Number of angular point, has to be even
  chopangle      = 0.d0       ! Angle in degree to chop forward peak
  
  pcore          = 0.0_dp     ! porosity core
  pmantle        = 0.0_dp     ! porosity mantle
  p_is_set       = .false.    ! flag if porosity has been set

  nm             = 0          ! number of materials - zero to start with
  nmant          = 0          ! number of mantle materials - zero to start with

  method         = 'DHS'      ! method to compute the opacities
  nmethod        = 0          ! number of method switches on the command line
  fmax           = 0.8_dp     ! maximum volume fraction DHS
  
  write_scatter  = .false.    ! Default is to not write scattering matrix
  for_radmc      = .false.    ! Default is to use optool conventions.

  ! ----------------------------------------------------------------------
  ! Initialize rho, because we need the fact that it has not been set
  ! to decide what to do with lnk files where it is missing
  ! ----------------------------------------------------------------------
  mat_rho(:) = 0.d0

  ! ----------------------------------------------------------------------
  ! Process the command line arguments
  ! ----------------------------------------------------------------------

  ! Prescan to get -q,-v,-debug, so they can be active during arg processing
  i = 1; call getarg(i,tmp)
  do while(tmp.ne.' ')
     if (tmp.eq.'-q')     quiet   = .true.
     if (tmp.eq.'-v')     verbose = .true.
     if (tmp.eq.'-debug') debug   = .true.
     if (tmp.eq.'-err')   stoperr = .true.
     i = i+1; call getarg(i,tmp)
  enddo

  ! Loop over all command line arguments
  i = 1; call getarg(i,tmp)

  do while(tmp.ne.' ')

     ! If the are two dashes, keep only one.
     if (tmp(1:2).eq.'--') tmp = tmp(2:)

     select case(tmp)

     case('?','-h','-help','help')
        if (.not. arg_is_present(i+1)) then
           call usage(); stop
        endif
        i=i+1
        call getarg(i,value)
        if (value(1:2).eq.'--') value = value(2:)
        if (.not. (value(1:1).eq.'-')) value = '-' // value
        call manual(trim(value))
        stop

     case('??','-man','-manual')
        call manual('all'); stop

     case('-version')
        write(stdo,*) "OpTool version 2.3, December 2026, (c) C. Dominik, M. Min & R. Tazaki"
        stop

     case('-update-data')
        call update_external_data(.false.); stop

     case('-update-data-force')
        call update_external_data(.true.); stop

     case('-list-data')
        ! An optional pattern selects the keys to show
        value = ' '
        if (i .lt. iargc()) call getarg(i+1,value)
        if (value(1:1) .eq. '-') value = ' '
        call list_external_data(value); stop

        ! ----------------------------------------------------------------------
        ! Definition of a material for the mix
        ! ----------------------------------------------------------------------
     case('-c','-m')
        i  = i+1
        nm = nm+1;
        if (nm .gt. 20) then
           write(stde,*) 'ERROR: too many materials'
           call stoperror
        endif

        ! First value is the material key or refindex file path
        call getarg(i,value); read(value,'(A)') mat_lnk(nm)
        if ((value .eq. '?') .or. (value .eq. '')) then
           call ListBuiltinMaterials()
           call hint_external_data(); stop
        endif

        ! Set the type
        if (tmp.eq.'-m') then
           ! This is the mantle material
           mat_loc(nm) = 'mantle'; nmant = nmant+1
        else
           ! This is a core material.
           mat_loc(nm) = 'core'
        endif

        if (arg_is_n_numbers(i,3)) then
           ! This is a material with specified n and k and rho
           it = index(value,':')
           if (.not. quiet) write(stde,*) &
                "WARNING: 3-value list read as material with n:k:rho: ",trim(value)
           read(value(1:it-1),*) mat_rfn(nm)
           value=value(it+1:)
           it = index(value,':')
           if (it.gt.0) then
              read(value(1:it-1),*) mat_rfk(nm)
              read(value(it+1:len(value)),*) mat_rho(nm)
              if (mat_rho(nm) .le. 0.d0) then
                 write(stde,*) 'ERROR: Density must be larger than zero: ',mat_rho(nm);
                 call stoperror
              endif
           else
              write(stde,*) 'ERROR: Please specify a density for artificial material: -c n:k:rho';
              call stoperror
           endif
           mat_cmd(nm) = .true.
        else
           mat_cmd(nm) = .false.
           ! Check if this is a valid material key or a file
           if (.not. is_key_or_file(trim(value),.true.)) then
              ! Maybe a key for a file in the external data directory
              if (.not. find_external_lnk(trim(value),lnkfile,.true.)) then
                 write(stde,*) "ERROR: not a material key or lnk file: ",trim(value)
                 call stoperror
              endif
           endif
        endif
                
        ! Second value is the mass fraction
        if (.not. arg_is_1_number(i+1)) then
           if (.not. quiet) write(stde,*) "WARNING: 1.0 used for missing mass fraction of material: ",trim(mat_lnk(nm))
           mat_mfr(nm) = 1.0d0
           goto 997
        else
           i = i+1; call getarg(i,value); read(value,*) mat_mfr(nm)
        endif
        if (mat_mfr(nm).eq.0d0) then
           if (.not. quiet) write(stde,*) &
                "WARNING: Ignoring material with zero mass fraction: ",trim(mat_lnk(nm))
           nm = nm-1
        endif

        ! There might be a density, as a third argument
        if (arg_is_1_number(i+1)) then
           i = i+1; call getarg(i,value); read(value,*) mat_rho(nm)
           if (mat_cmd(nm)) then
              write(stde,*) "ERROR: rho specified twice (in name and after MFRAC) for material: ", &
                   trim(mat_lnk(nm))
              call stoperror
           endif
           if (mat_rho(nm) .le. 0.d0) then
              write(stde,*) 'ERROR: Density must be larger than zero: ',mat_rho(nm);
              call stoperror
           endif
        endif
997     continue
        ! ----------------------------------------------------------------------
        ! Special compositions known in the literature
        ! ----------------------------------------------------------------------
     case('-diana','-dsharp','-dsharp-no-ice')
        if (nm.gt.0) then
           write(stde,*) "ERROR: Standard mixtures must be specified before any additional materials"
           call stoperror
        endif
        if (tmp.eq.'-diana') then
           nm = 2
           mat_lnk(1) = 'pyr-mg70'; mat_loc(1) = 'core'; mat_mfr(1) = 0.87d0
           mat_lnk(2) = 'c-z'     ; mat_loc(2) = 'core'; mat_mfr(2) = 0.1301d0
           pcore      = 0.25d0
           p_is_set   = .true.
        elseif (tmp.eq.'-dsharp') then
           nm = 4
           mat_lnk(1) = 'astrosil'; mat_loc(1) = 'core'; mat_mfr(1) = 0.3291d0
           mat_lnk(2) = 'c-org'   ; mat_loc(2) = 'core'; mat_mfr(2) = 0.3966d0
           mat_lnk(3) = 'fes'     ; mat_loc(3) = 'core'; mat_mfr(3) = 0.0743d0
           mat_lnk(4) = 'h2o-w'   ; mat_loc(4) = 'core'; mat_mfr(4) = 0.2000d0
           pcore      = 0.d0
           p_is_set   = .true.
        elseif (tmp.eq.'-dsharp-no-ice') then
           nm = 3
           mat_lnk(1) = 'astrosil'; mat_loc(1) = 'core'; mat_mfr(1) = 0.3291d0
           mat_lnk(2) = 'c-org'   ; mat_loc(2) = 'core'; mat_mfr(2) = 0.3966d0
           mat_lnk(3) = 'fes'     ; mat_loc(3) = 'core'; mat_mfr(3) = 0.0743d0
           pcore      = 0.d0
           p_is_set   = .true.
        endif
        ! ----------------------------------------------------------------------
        ! Grain size setup
        ! ----------------------------------------------------------------------
     case('-a')
        ! ----------------------------------------------------------------------
        ! -a expects 1, 2, 3, or 4 values:  amin [amax [apow [na]]]
        !                                   amin amax amean:asig [na]
        !                                   sizedist_file
        ! ----------------------------------------------------------------------
        if (.not. arg_is_1_number(i+1)) then
           if (arg_is_present(i+1)) then
              if (arg_is_switch(i+1)) then
                 write(stde,*) "ERROR: -a needs 1-4 values: amin [amax [na [apow]]]"
                 call stoperror
              endif
              i=i+1
              call getarg(i,sdfile)
              inquire (file=trim(sdfile),exist=file_exists)
              if (file_exists) then
                 call checkout_sdfile(sdfile,amin,amax,na)
                 sdkind = 'file'
              else
                 write(stde,*) "Size distribution file does not exist: ",trim(sdfile)
                 call stoperror
              endif
           else
              write(stde,*) "ERROR: -a needs 1-4 values: amin [amax [na [apow]]]"
              call stoperror
           endif
        endif
        if (trim(sdfile).eq.'') then
           ! There are numbers present, get the values
           i=i+1; call getarg(i,value); call uread(value,amin)
           ! Let's see if there is more, we expect amax
           if (arg_is_1_number(i+1)) then
              i=i+1; call getarg(i,value); call uread(value,amax)
              if (amax .lt. 0d0) then
                 ! FIXME: Take this out?
                 if (amin+amax .le. 0d0) then
                    write(stde,'(" ERROR: delta a cannot be larger than a: ",F10.2,F10.2)') amin,amax
                    call stoperror
                 endif
                 amin = amin+amax; amax = amin-2d0*amax
                 apow = 0.d0
              endif
              ! Let's see if there is more, we expect apow, or other sizedistribution parameters.
              ! First we exclude switches and material specifications
              if (arg_is_present(i+1) .and. (.not. arg_is_switch(i+1)) &
                   .and. arg_is_number(i+1) .and. (.not. arg_is_n_numbers(i+1,3))) then
                 ! OK, we have something describing a size distribution
                 i=i+1; call getarg(i,value);
                 it = index(value,':')
                 if (it .gt. 0) then
                    ! We seem to have 2 numbers; so we have a (log-)normal size distribution
                    read(value(1:it-1),*) amean
                    ! The following check should no longer be necessary.
                    if (index(value(it+1:len(value)),':').gt.0) then
                       write(stde,'(" ERROR: Problems interpreting argument: ",A)') trim(value)
                       call stoperror
                    endif
                    read(value(it+1:len(value)),*) asig
                    sdkind = 'norm'  ! could still also be lgnm, decide later
                 else if (arg_is_1_number(i)) then
                    ! Just one number - we have a powerlaw
                    read(value,*) apow
                    sdkind = 'apow'
                 endif
                 ! Let's see if there is more, we expect na
                 if (arg_is_1_number(i+1)) then
                    i=i+1; call getarg(i,value); read(value,*) na
                 endif
              endif
           else
              ! There was only 1 number after -a.  Set up single grain size computation
              ! If na has already been set, do not change it - we will check this later
              amax = amin;
              if (na.eq.0) na = 1;
           endif
        endif
     case('-amin')
        i = i+1; call getarg(i,value); call uread(value,amin)
     case('-amax')
        i = i+1; call getarg(i,value); call uread(value,amax)
     case('-apow')
        i = i+1; call getarg(i,value); read(value,*) apow
     case('-amean')
        i = i+1; call getarg(i,value); read(value,*) amean
        sdkind = 'norm'
     case('-asig')
        i = i+1; call getarg(i,value); read(value,*) asig
        sdkind = 'norm'
     case('-na')
        i = i+1; call getarg(i,value); read(value,*) na

        ! ----------------------------------------------------------------------
        ! Wavelength setup
        ! ----------------------------------------------------------------------
     case('-l')
        ! ----------------------------------------------------------------------
        ! -l expects a file name, or 1-3 numbers: lmin [lmax [nlam]]
        ! ----------------------------------------------------------------------
        if (.not. arg_is_value(i+1)) then
           write(stde,*) "ERROR: -l needs a file or numbers as values"
           call stoperror
        else if (.not. arg_is_number(i+1)) then
           ! Could be a file name.  If yes, read the lambda grid from it
           call getarg(i+1,value)
           call require_file(trim(value))
           i=i+1
           call read_lambda_grid(trim(value))
           lmin = minval(lam); lmax = maxval(lam)
        else
           ! We have a number, should be lmin
           i = i+1; call getarg(i,value); call uread(value,lmin)
           ! Let's see if there is more, we expect lmax
           if (arg_is_1_number(i+1)) then
              i = i+1; call getarg(i,value); call uread(value,lmax)
              ! Let's see if there is more, we expect nlam
              if (arg_is_1_number(i+1)) then
                 i=i+1; call getarg(i,value); if (value.ne.'') read(value,*) nlam
              endif
           else
              ! only lmin was given, set up single lambda computation
              lmax = lmin; nlam = 1;
           endif
        endif
     case('-lmin')
        i = i+1; call getarg(i,value); call uread(value,lmin)
     case('-lmax')
        i = i+1; call getarg(i,value); call uread(value,lmax)
     case('-nlam','-nl')
        i = i+1; call getarg(i,value); read(value,*) nlam

        ! ----------------------------------------------------------------------
        ! Grain geometry, including the method: DHS, MMF, CDE, or spheroids
        ! ----------------------------------------------------------------------
     case('-p','-porosity')
        i = i+1;  call getarg(i,value); read(value,*) pcore
        if (arg_is_1_number(i+1)) then
           i=i+1; call getarg(i,value); read(value,*) pmantle
        else
           pmantle = pcore
        endif
        p_is_set = .true.
     case('-dhs','-fmax','-mie')
        method = 'DHS'; nmethod = nmethod+1
        if (tmp.eq.'-mie') then
           fmax = 0.
        else if (arg_is_1_number(i+1)) then
           i = i+1; call getarg(i,value); read(value,*) fmax
        else
           fmax = 0.8
        endif
     case('-xlim')
        if (arg_is_1_number(i+1)) then
           i = i+1; call getarg(i,value); read(value,*) xlim
        else
           write(stde,*) "ERROR: -xlim needs a numeric value"
           call stoperror
        endif
     case('-xlim_dhs')
        if (arg_is_1_number(i+1)) then
           i = i+1; call getarg(i,value); read(value,*) xlim_dhs
        else
           write(stde,*) "ERROR: -xlim_dhs needs a numeric value"
           call stoperror
        endif
     case('-xlim_sph')
        if (arg_is_1_number(i+1)) then
           i = i+1; call getarg(i,value); read(value,*) xlim_sph
        else
           write(stde,*) "ERROR: -xlim_sph needs a numeric value"
           call stoperror
        endif
     case('-mmf','-mmfss')
        method = 'MMF'; nmethod = nmethod+1
        if (tmp.eq.'-mmfss') then
           ! FIXME: Should this be wrapped into a test for -q ?
           write(stde,*) "WARNING: We will use the assumption of single scattering to compute the"
           write(stde,*) "         MMF matrix elements when the phase shift is too large. See UserGuide."
           mmfss = .true.
        endif
        ! Set the defaults first, so that all three values are defined
        ! no matter how many of them are given on the command line.
        mmf_a0     = 0.1d0  ! monomer radius in micron
        mmf_struct = 0.2d0  ! a filling factor of 20%
        mmf_kf     = 0d0    ! zero means: compute the prefactor from Df
        if (arg_is_1_number(i+1)) then
           i=i+1; call getarg(i,value); call uread(value,mmf_a0)
           if (arg_is_1_number(i+1)) then
              i=i+1; call getarg(i,value); read(value,*) mmf_struct
              if (arg_is_1_number(i+1)) then
                 i=i+1; call getarg(i,value); read(value,*) mmf_kf
              endif
           endif
        endif
     case('-cde')
        method = 'CDE'; nmethod = nmethod+1
     case('-spheroid')
        ! The axis ratio is a number like 1.5, or a fraction like 3/2
        method = 'SPH'; nmethod = nmethod+1
        call getarg(i+1,value); islash = index(value,'/')
        if (arg_is_1_number(i+1)) then
           i = i+1; read(value,*) sph_ba
        else if (string_is_number(value(1:islash-1)) &
             .and. string_is_number(trim(value(islash+1:)))) then
           i = i+1; read(value(1:islash-1),*) sph_ba; read(value(islash+1:),*) denom
           if (denom .eq. 0d0) then
              write(stde,*) "ERROR: -spheroid B/A: A must not be zero"
              call stoperror
           endif
           sph_ba = sph_ba/denom
        else
           write(stde,*) "ERROR: -spheroid needs the axis ratio b/a as a value"
           call stoperror
        endif

        ! ----------------------------------------------------------------------
        ! Various other switches
        ! ----------------------------------------------------------------------
     case('-o')
        if (arg_is_value(i+1)) then
           i=i+1; call getarg(i,outdir)
        else
           outdir = 'output'
        endif
     case('-s','-scatter','-scat')
        write_scatter=.true.
        if (arg_is_1_number(i+1)) then
           ! Change size of the angle grid
           i=i+1; call getarg(i,value); read(value,*) nang
        endif
     case('-sp','-sparse')
        write_scatter=.true.
        if (arg_is_1_number(i+1) .and. (arg_is_1_number(i+2))) then
           ! Two numbers. This is a wavelength range for a sparse file
           nsparse = nsparse+1
           if (nsparse.gt.10) then
              write(stde,*) "ERROR: To many sparse file ranges (10 is max)"
              call stoperror
           endif
           i=i+1; call getarg(i,value); call uread(value,l1)
           i=i+1; call getarg(i,value); call uread(value,l2)
           if (l1.lt.l2) then
              scatlammin(nsparse) = l1; scatlammax(nsparse) = l2
           else
              scatlammin(nsparse) = l2; scatlammax(nsparse) = l1
           endif
        else if (arg_is_1_number(i+1)) then
           ! One number. One specific wavelength
           i=i+1; call getarg(i,value); call uread(value,l1)
           nsparse = nsparse+1
           scatlammin(nsparse) = l1; scatlammax(nsparse) = l1
        else
           write(stde,*) "ERROR: -sparse needs one or two wavelengths"
           call stoperror
        endif
     case('-chop')
        if (.not. arg_is_value(i+1)) then
           chopangle = 2.d0
        else
           i=i+1; call getarg(i,value); read(value,*) chopangle
        endif
     case('-radmc','-radmc3d')
        for_radmc = .true.
        if (arg_is_value(i+1)) then
           call getarg(i+1,value)
           if ((.not. quiet) .and. &
                (is_key_or_file(trim(value),.false.) .or. &
                find_external_lnk(trim(value),lnkfile,.false.) .or. &
                string_is_n_numbers(trim(value),3))) then
              ! The optional -radmc label is also a material key, this is ambiguous
              write(stde,*) "WARNING: Ambiguous argument could be meant as (another) material key"
              write(stde,*) "         ... but is read as optional RADMC-3D label: ",trim(tmp)," ",trim(value)
              write(stde,*) "         ... Use -c or reorder args to disambiguate"
           endif
           if (is_file(trim(value)) .or. (scan(value,"/").gt.0)) then
              ! It is a file, treat as core material
              tmp = 'FoRcE_-c_FoRcE'
              i=i+1
           else
              i=i+1
              call getarg(i,radmclbl)
           endif
        endif
     case('-fits')
        write(stde,*) 'ERROR: FITS output has been removed from optool.'
        write(stde,*) '       Use the python module instead, for example:'
        write(stde,*) '         p = optool.particle("optool ... -s")'
        write(stde,*) '         p.write_fits("dustkappa.fits")'
        call stoperror
     case('-d')
        split = .true.
        if (arg_is_value(i+1)) then
           i=i+1; call getarg(i,value); read(value,*) nsubgrains
        endif
     case('-q')
        ! Be less noisy
        quiet = .true.
     case('-v')
        ! Be more noisy
        verbose = .true.
     case('-err')
        stoperr = .true.
     case('-print')
        ! FIXME: quiet = .true.
        justnum = 'x'
        justnum_angle = -1.
        if (arg_is_value(i+1)) then
           i=i+1; call getarg(i,value)
           iop = index(value,'[')
           icp = index(value,']')
           if ((iop.gt.0).and.(icp.gt.0).and.(iop.lt.icp-1)) then
              read(value(iop+1:icp-1),*) justnum_angle
              value = trim(value(1:iop-1))
           endif
           select case(trim(value))
           case('?')
              ! Show what option are available for -print
              write(stdo,*) 'Keywords for -print KEYWORD. Output to STDOUT, for each lambda.'
              write(stdo,*) 'Headers will be printed to STDERR for viewing convenience - '
              write(stdo,*) '        they will not show up in a pipe or redirect.'
              write(stdo,*) ' KEYS    |  ACTION'
              write(stdo,*) '-----------------------------------------------------------------------------'
              write(stdo,*) '         :  print LAM KABS KSCA KEXT G'
              write(stdo,*) 'a | kabs :  print the absorption opacity'
              write(stdo,*) 's | ksca :  print the scattering opacity'
              write(stdo,*) 'e | kext :  print the extinction opacity'
              write(stdo,*) 'g | gsca :  print the asymmetry factor G'
              write(stdo,*) 'm | lnk  :  print mixed refractive index LAM N K'
              write(stdo,*) 'f | fmat :  print ANG F11 F12 F22 F33 F34 F44.   f[67] selects just ~67 deg.'
              write(stdo,*) 'p | pol  :  print ANG F11 F12 |F12/F11|      .   p[21] selects just ~21 deg.'
              stop
              ! Select the right single-character key
           case('all')              ; justnum = 'x'
           case('kabs','a')         ; justnum = 'a'
           case('ksca','kscat','s') ; justnum = 's'
           case('kext','e')         ; justnum = 'e'
           case('g','gsca','gscat') ; justnum = 'g'
           case('lnk','m')          ; justnum = 'l'
           case('f','F')            ; justnum = 'f'
           case('ip','p')           ; justnum = 'p'
           case default
              i=i-1
              write(stde,*) 'WARNING: "',trim(value),'" is not a -print key. Trying core material...';
           endselect
        endif
     case ('-tex')
        ! run optool2tex with the same command line arguments
        call run_optool2tex()
     case('-debug')
        ! More info to STDOUT
        debug = .true.
     case('-w')
        ! Write some files and exit without doing a computation
        write_grd = .true.
        blendonly = .true.
     case('-wgrid')
        ! Write the sitze distribution sizedist.dat
        write_grd = .true.
     case('-b','-blendonly')
        ! Write blended refractive index to file and exit
        blendonly = .true.
     case('-feature')
        if (.not. arg_is_value(i+1)) then
           write(stde,*) "ERROR: -feature switch needs value"
           call stoperror
        endif
        i=i+1; call getarg(i,value); read(value,*) feature
        select case(trim(feature))
        case('multi')
#ifdef USE_MULTI
           write(stdo,'(A)') 'True'
#else
           write(stdo,'(A)') 'False'
#endif
           stop
        case('gfortran')
#ifdef USE_GFORTRAN
           write(stdo,'(A)') 'True'
#else
           write(stdo,'(A)') 'False'
#endif
           stop
        case('ifort')
#ifdef USE_IFORT
           write(stdo,'(A)') 'True'
#else
           write(stdo,'(A)') 'False'
#endif
           stop
        case default
           write(stde,*) "ERROR: No information for feature: ",trim(feature)
           stop
        end select
     case default
        if (arg_is_switch(i)) then
           write(stde,*) "ERROR: Option or Arg: >",trim(tmp),'> not recognized'
           write(stde,*) "For help, try: optool -h     ... or find the user guide OpTool.pdf"
           stop
        else
           if (debug) write(stde,*) trim(tmp),' will be interpreted as a material'
           tmp = 'FoRcE_-c_FoRcE'
        endif
     end select
     if (tmp .eq. 'FoRcE_-c_FoRcE') then
        tmp = '-c'
        i = i-1
     else
        i = i+1
        call getarg(i,tmp)   ! Get the next argument for the loop.
     endif
  enddo

  ! ----------------------------------------------------------------------
  ! Sanity checks and preparations
  ! ----------------------------------------------------------------------

  ! *** Materials
  if (nm .ge. 20) then
     write(stde,*) 'ERROR: Too many materials'
     call stoperror
  endif
  if ( (nm.eq.nmant) .and. (nm.gt.0) ) then
     write(stde,*) "ERROR: at least one core material must be specified"
     call stoperror
  endif

  ! *** Porosity
  if ( (pcore.lt.0d0).or.(pcore.ge.1d0).or.(pmantle.lt.0d0).or.(pmantle.ge.1d0) ) then
     write(stde,*) "ERROR: prosities must be 0 <= p < 1"
     call stoperror
  endif

  if ((justnum .ne. ' ') .and. split) then
     write(stde,*) "ERROR: -print does not work in connection with -d splitting"
     call stoperror
  endif
  
  ! *** Grain size distribution
  if ( (amin.le.0d0) .or. (amax.le.0d0) ) then
     write(stde,*) 'ERROR: Both amin and amax need to be positive numbers',amin,amax
     call stoperror
  endif
  if (amin .gt. amax) then
     ! Swap min and max values
     dum = amin; amin = amax; amax = dum
  endif
  if (na .eq. 0) then
     ! set sampling of the grain radius: 15 per decade, min 5
     na = max(5,int((log10(amax)-log10(amin))*15d0+1d0))
  endif
  if ( (amin.eq.amax) .and. (na.ne.1) ) then
     write(stde,*) 'WARNING: Setting na=1 because amin=amax'
     na = 1
  endif
  if (sdkind .eq. 'apow') then
     if (apow .lt. 0d0) then
        write(stde,*) 'WARNING: Unusual negative value for apow. apow=-3 means f(a)~a^(+3)'
     endif
     amean = 0.d0; asig=0.d0
  else if (sdkind .eq. 'file') then
     !amean = 0.d0; asig=0.d0; apow = 0.d0
  else if (sdkind .eq. 'norm') then
     !apow = 0.d0
     if (amean .le. 0.d0) then
        write(stde,*) "ERROR: amean must be positive for (log-)normal distribution"
        call stoperror
     endif
     if (asig .eq. 0.d0) then
        write(stde,*) "ERROR: asig cannot be zero for (log-)normal distribution"
        call stoperror
     else if (asig .gt. 0.d0) then
        sdkind = 'lgnm'
   else if (asig .lt. 0.d0) then
        sdkind = 'norm'  ! redundant, but for clarity
     endif
  endif
  
  ! *** Wavelength grid
  if ( (lmin.le.0d0) .or. (lmax.le.0d0) ) then
     write(stde,*) 'ERROR: Both lmin and lmax need to be positive numbers',lmin,lmax
     call stoperror
  endif
  if (lmin .gt. lmax) then
     ! Swap min and max values
     dum = lmin; lmin = lmax; lmax = dum
  endif
  if (nlam .eq. 0) then
     ! The user wants an automatic grid
     if (allocated(lam)) then
        ! The grid was read from a file, use all of it
        nlam = size(lam)
     else if (lmin .eq. lmax) then
        nlam = 1
     else
        autolam = .true.
     endif
  endif
  if ( (nlam.le.1) .and. (lmin.ne.lmax) .and. (.not. autolam)) then
     write(stde,*) 'ERROR: More than one wavelength point needed to sample a range',lmin,lmax,nlam
     call stoperror
  endif
  if ( (lmin.eq.lmax) .and. (nlam.ne.1) ) then
     write(stde,*) 'WARNING: Setting nlam=1 because lmin=lmax'
     nlam = 1
  endif
  if ((nsparse.gt.0) .and. (.not. quiet)) then
     write(stde,*) 'WARNING: Creating a sparse scattering matrix file'
  endif
  
  ! *** DHS
  if (method .eq. 'DHS') then
     if ((fmax.lt.0.d0) .or. (fmax.ge.1.d0)) then
        write(stde,*) 'ERROR: fmax for DHS must be >0 and <1'
        call stoperror
     endif
  endif

  ! *** MMF
  if (method .eq. 'MMF') then
     if (mmf_struct .gt. 3.0d0) then
        write(stde,*) 'ERROR: Fractal dimension needs to be between 1 and 3'
        call stoperror
     endif
     if (mmf_struct .le. 0d0) then
        write(stde,*) 'ERROR: MMF structure parameter needs to be positive'
        call stoperror
     endif
     if (mmf_a0 .ge. amin) then
        write(stde,*) 'ERROR: Minimum grain size cannot be smaller than monomer size'
        call stoperror
     endif
  endif

  ! *** Method
  if (nmethod .gt. 1) then
     write(stde,*) "ERROR: More than one of -dhs, -mie, -mmf, -cde, -spheroid was given."
     write(stde,*) "       These methods cannot be combined."
     call stoperror
  endif

  ! *** CDE
  if (method .eq. 'CDE') then
     if (lmin .le. 2.d0*pi*amax) then
        write(stde,'("WARNING: CDE requires Rayleigh limit, but 2 pi a_max/lambda_min =",1p,e8.1)') &
             2.d0*pi*amax/lmin
     endif
  endif

  ! *** Spheroids
  if (method .eq. 'SPH') then
     if (sph_ba .le. 0d0) then
        write(stde,*) 'ERROR: The axis ratio of a spheroid must be positive'
        call stoperror
     endif
  endif

  ! *** Angular grid
  if (mod(nang,2) .eq. 1) then
     write(stde,*) 'ERROR: The number of angles in -s NANG must be even'
     call stoperror
  endif
  if ((method .eq. 'DHS') .and. (fmax .gt. 0d0) .and. (nang .gt. 2880)) then
     ! DMiLay has a hard limit of 1440 angles per hemisphere.  Beyond that
     ! it fails, and every DHS step would silently be replaced by Mie.
     write(stde,*) 'ERROR: DHS allows at most 2880 angles in -s NANG'
     call stoperror
  endif

  ! *** Other checks
  if (split .and. blendonly) then
     if (.not. quiet) write(stde,*) 'WARNING: Turning off -s for -blendonly'
     split = .false.
  endif
  if (split .and. (sdkind .ne. 'apow')) then
     write(stde,*) "ERROR: Please only use -d with a powerlaw size distribution"
     call stoperror
  endif

  ! *** Output files
  if (trim(outdir) .ne. '') then
     call make_directory(outdir)
  endif
  meanfile       = make_file_path(outdir,"dustkapmean.dat")
  sdoutfile      = make_file_path(outdir,"optool_sd.dat")
  lamoutfile     = make_file_path(outdir,"optool_lam.dat")
  mixoutfile     = make_file_path(outdir,"optool_mix.lnk")

  ! ----------------------------------------------------------------------
  ! Default grain composition if nothing is specified
  ! ----------------------------------------------------------------------
  if (nm.eq.0) then
     ! Set default composition will set a default composition here, the DIANA opacities
     if (.not. quiet) then
        write(stde,'("No materials specified, using DIANA standard")')
     endif
     nm = 2
     mat_lnk(1) = 'pyr-mg70' ; mat_loc(1)  = 'core' ; mat_mfr(1)     = 0.87d0
     mat_lnk(2) = 'c-z'      ; mat_loc(2)  = 'core' ; mat_mfr(2)     = 0.1301d0
     if (.not. p_is_set) then ! we do respect a different porosity when set
        pcore      = 0.25d0
     end if
  endif
  mat_nm   = nm

  ! ----------------------------------------------------------------------
  ! Sort the materials to make sure that core materials come first
  ! ----------------------------------------------------------------------
  it  = nm  ! target: where to move the next mantle material
  mat_nmc = nm; mat_nmm = 0
  do il = nm,1,-1 ! il loops down, checking all materials
     if (mat_loc(il).eq.'mantle') then
        mat_nmc = mat_nmc-1
        mat_nmm = mat_nmm+1
        if (il.lt.it) then
           dumc = mat_lnk(il); mat_lnk(il)=mat_lnk(it); mat_lnk(it)=dumc;
           dumc = mat_loc(il); mat_loc(il)=mat_loc(it); mat_loc(it)=dumc;
           dum  = mat_mfr(il); mat_mfr(il)=mat_mfr(it); mat_mfr(it)=dum;
           dum  = mat_rho(il); mat_rho(il)=mat_rho(it); mat_rho(it)=dum;
           duml = mat_cmd(il); mat_cmd(il)=mat_cmd(it); mat_cmd(it)=duml;
           dum  = mat_rfn(il); mat_rfn(il)=mat_rfn(it); mat_rfn(it)=dum;
           dum  = mat_rfk(il); mat_rfk(il)=mat_rfk(it); mat_rfk(it)=dum;
           it = it-1
        endif
     endif
  enddo

  ! ----------------------------------------------------------------------
  ! Warn if astrodust is used in a way it was not derived for
  ! ----------------------------------------------------------------------
  ! Astrodust (Draine & Hensley 2021) is not a laboratory material, but
  ! a complete grain model.  The dielectric function was solved for, so
  ! that 1.4:1 oblate spheroids with 20% porosity reproduce the observed
  ! opacity of the diffuse ISM.  That is -spheroid 1.4, and compact
  ! spheres (-mie) come close to it.  Everything else optool can do to
  ! a material does not.
  duml = .false.
  do il = 1,nm
     if (trim(mat_lnk(il)) .eq. 'astrodust') duml = .true.
  enddo
  if (duml .and. (.not. quiet)) then
     if ( ((method .eq. 'DHS') .and. (fmax .gt. 0d0)) &
          .or. (method .eq. 'MMF') .or. (method .eq. 'CDE') &
          .or. ((method .eq. 'SPH') .and. (abs(sph_ba-1.4d0) .gt. 1d-3)) &
          .or. (pcore .gt. 0d0) .or. ((mat_nmm .gt. 0) .and. (pmantle .gt. 0d0)) &
          .or. (nm .gt. 1) ) then
        write(stde,*) "WARNING: astrodust is a complete grain model, derived for 1.4:1 oblate"
        write(stde,*) "         spheroids with porosity P=0.2. Use it alone, and with -spheroid 1.4"
        write(stde,*) "         or -mie. Here:"
        if ((method .eq. 'DHS') .and. (fmax .gt. 0d0)) &
             write(stde,*) "         - DHS with fmax>0 is used (the default)"
        if (method .eq. 'MMF') &
             write(stde,*) "         - MMF aggregates are used"
        if (method .eq. 'CDE') &
             write(stde,*) "         - CDE is used"
        if (method .eq. 'SPH') &
             write(stde,*) "         - spheroids with an axis ratio different from 1.4 are used"
        if ((pcore .gt. 0d0) .or. ((mat_nmm .gt. 0) .and. (pmantle .gt. 0d0))) &
             write(stde,*) "         - porosity is added with -p, the 20% are already included"
        if (mat_nmc .gt. 1) &
             write(stde,*) "         - it is mixed with other materials"
        if (mat_nmm .gt. 0) &
             write(stde,*) "         - a mantle is present"
        write(stde,*) "         Opacities will not match the Astrodust model. See the User Guide."
     endif
  endif

  ! ----------------------------------------------------------------------
  ! Make a logarithmic lambda grid, unless read in from file
  ! ----------------------------------------------------------------------
  if (allocated(lam)) then
     ! Lam was allocated by reading from a file
     continue
  else
     if (autolam) then
        ! Start with a very fine grid, with steps of 0.1%.  The final
        ! grid is selected from it when we know the refractive indices.
        nlam = min(max(nint(log(lmax/lmin)/1d-3),1000),20000) + 1
     endif
     allocate(lam(nlam))
     if (nlam.eq.1) then
        lam(1) = lmin
     else
        do i = 1,nlam
           lam(i)=10.0_dp**(log10(lmin)+log10(lmax/lmin)*(i-1)/(nlam-1))
        enddo
     endif
  endif

  ! Allocate space for the refractive indices
  allocate(mat_e1(nm+1,nlam),mat_e2(nm+1,nlam))

  ! ----------------------------------------------------------------------
  ! Get the refractory index data for all materials
  ! ----------------------------------------------------------------------
  allocate(e1d(nlam),e2d(nlam))
  do im=1,nm
     if (mat_cmd(im)) then
        ! This is a case where n and k were given on the command line
        mat_e1(im,1:nlam)    = mat_rfn(im)
        mat_e2(im,1:nlam)    = mat_rfk(im)
     else
        lnkfile = mat_lnk(im)
        if (.not. is_key_or_file(trim(mat_lnk(im)),.true.)) then
           ! A key for a file in the external data directory
           if (find_external_lnk(trim(mat_lnk(im)),lnkfile,.true.)) then
              if (.not. quiet) then
                 write(stde,'("Reading external lnk file: ",A)') trim(lnkfile)
                 write(stde,'("   Please cite the original source of this data, see the file header.")')
              endif
           endif
        endif
        call GetAndRegridLNK(lnkfile,lam(1:nlam),e1d(1:nlam),e2d(1:nlam), &
             nlam,.true.,mat_rho(im))
        if (mat_rho(im) .le. 0.d0) then
           write(stde,'("ERROR: Density of material must be >0, but rho=",f6.2," in ",A)') &
                mat_rho(im),trim(mat_lnk(im))
           call stoperror
        endif
        mat_e1(im,1:nlam)    = e1d(1:nlam)
        mat_e2(im,1:nlam)    = e2d(1:nlam)
     endif
  enddo
  deallocate(e1d,e2d)

  ! ----------------------------------------------------------------------
  ! Now we know the refractive indices and can choose the wavelengths
  ! ----------------------------------------------------------------------
  if (autolam) then
     call choose_lambda_grid(pcore,pmantle,mat_mfr,nm)
  endif

  allocate(iscatlam(nlam)); iscatlam=0
  if (nsparse.gt.0) then
     call prepare_sparse()
  endif  

  if (write_grd) then
     if (.not. quiet) write(stde,'("Writing wavelength grid to file optool_lam.dat")')
     open(unit=20,file=lamoutfile)
     write(20,'("# Wavelength grid written by optool, can be read back in with -l optool_lam.dat")')
     write(20,'("# First line: number of wavelengths")')
     write(20,'("# Then one lambda per line, in micrometer")')
     write(20,*) nlam
     do i=1,nlam
        write(20,'(e18.5)') lam(i)
     enddo
     close(unit=20)
  endif
  
  ! ----------------------------------------------------------------------
  ! Write a setup summary to the screen
  ! ----------------------------------------------------------------------
  if (verbose) then
     call write_header(6,'',amin,amax,apow,amean,asig,na,lmin,lmax, &
          pcore,pmantle,0.0d0,fmax,mmf_a0,mmf_struct,mat_mfr,mat_nm)
  endif

  ! ----------------------------------------------------------------------
  ! For MMF: precompute the Gaunt-type coefficients a(nu,n,p), b(nu,n,p)
  ! once, for the largest truncation order that can occur on this
  ! wavelength grid (set by the monomer size parameter at the shortest
  ! wavelength; same formula as nstop in meanscatt).  The coefficients
  ! are pure geometry -- independent of wavelength, material, grain size,
  ! and aggregate structure.  This must happen here, in serial code: with
  ! -d, ComputePart itself runs inside an OpenMP loop.  The cache is
  ! read-only afterwards, so the parallel regions below need no locking.
  ! ----------------------------------------------------------------------
  if (method .eq. 'MMF') then
     dum = 2.0_dp*pi*mmf_a0/minval(lam(1:nlam))
     call gaunt_cache_init(nint(dum + 4.0_dp*dum**(1.0_dp/3.0_dp) + 2.0_dp))
  endif

  ! ----------------------------------------------------------------------
  ! Loop for splitting the output into files by grain size
  ! ----------------------------------------------------------------------
  if (split) then
     if (.not. quiet) write(stde,'("Computing opacities for ",I3," different grain size bins")') na
     nsub = nsubgrains
     if (mod(nsub,2).eq.0) nsub = nsub+1
     afact = (amax/amin)**(1.d0/real(na))   ! factor to next grain size
     afsub = afact**(1.d0/real(nsub-1))     ! Factor to next subgrain size
     ndone = 0; call tellertje(ndone,na,quiet)
     
     !$OMP parallel do if (split)                                      &
     !$OMP default(none)                                               &
     !$OMP shared(amin,afact,afsub,nsub,apow,amean,asig)               &
     !$OMP shared(fmax,pcore,pmantle)                                  &
     !$OMP shared(lmin,lmax,ndone,na,mat_mfr,mat_rho,mat_nm,nlam,nang) &
     !$OMP shared(outdir,write_scatter,for_radmc,radmclbl)             &
     !$OMP shared(quiet,mmf_a0,mmf_struct,mmf_kf,mmfss)                &
     !$OMP shared(stdi,stdo,stde)                                      &
     !$OMP private(ia,asplit,aminsplit,amaxsplit,label,p)              &
     !$OMP schedule(dynamic,1)
     do ia=1,na

        ! Allocate the particle structure
        ! We do this inside the loop, because iFort in combination with
        ! OpenMP crashes if we expect it to properly handle the composite
        ! and dynamically allocated p as a private variable.
        ! This is a bit wasteful in a non-parallel version of the code,
        ! because the allocation/deallocation is then repeated na times,
        ! unnecessarily.
        allocate(p%Kabs(nlam),p%Kext(nlam),p%Ksca(nlam),p%g(nlam),p%F(nlam))
        allocate(p%testscat(nlam))
        do i=1,nlam
           allocate(p%F(i)%F11(nang),p%F(i)%F12(nang),p%F(i)%F22(nang))
           allocate(p%F(i)%F33(nang),p%F(i)%F34(nang),p%F(i)%F44(nang))
        enddo

        asplit    = amin  *afact**real(ia-1d0+0.5d0)
        aminsplit = asplit*afsub**real(-nsub/2)
        amaxsplit = asplit*afsub**real(+nsub/2)
        call ComputePart(p,ia,aminsplit,amaxsplit,apow,amean,asig,nsub,fmax,mmf_a0,mmf_struct,mmf_kf, &
             pcore,pmantle,mat_mfr,mat_nm,.false.)

        ! Outout is done serially, to avoid file handle conflicts
        !$OMP critical
        ndone = ndone + 1
        call tellertje(ndone,na,quiet)
        write(label,'(I3.3)') ia
        if ((.not. p%scat_ok) .and. (.not. quiet)) then
           if (mmfss) then
              write(stde,'("WARNING: opacities OK, but some F_nn,g_asym may not be accurate")')
              write(stde,'("         particle ",I3,", a=",F10.3," lam<=",F10.3)') &
                   ia,asplit,p%scat_ok_lmin
           else
              write(stde,'("WARNING: opacities OK, but some F_nn,g_asym set to zero")')
              write(stde,'("         particle ",I3,", a=",F10.3," lam<=",F10.3)') &
                   ia,asplit,p%scat_ok_lmin
           endif
        endif
        if (radmclbl .ne. ' ') label = trim(radmclbl) // "_" // label
        call write_ascii_file(p,aminsplit,amaxsplit,apow,amean,asig,nsub,lmin,lmax, &
             fmax,mmf_a0,mmf_struct,pcore,pmantle,mat_mfr,mat_nm, &
             label,write_scatter,for_radmc,.false.)
        !$OMP end critical
        do i=1,nlam
           deallocate(p%F(i)%F11,p%F(i)%F12,p%F(i)%F22,p%F(i)%F33,p%F(i)%F34,p%F(i)%F44)
        enddo
        deallocate(p%Kabs,p%Kext,p%Ksca,p%g,p%F,p%testscat)
     enddo
     !$OMP end parallel DO
     stop

  else

     ! Allocate the particle structure
     allocate(p%Kabs(nlam),p%Kext(nlam),p%Ksca(nlam),p%g(nlam),p%F(nlam))
     allocate(p%testscat(nlam))
     do i=1,nlam
        allocate(p%F(i)%F11(nang),p%F(i)%F12(nang),p%F(i)%F22(nang))
        allocate(p%F(i)%F33(nang),p%F(i)%F34(nang),p%F(i)%F44(nang))
     enddo
     ! ----------------------------------------------------------------------
     ! Call the main routine to compute the opacities and scattering matrix
     ! ----------------------------------------------------------------------
     call ComputePart(p,0,amin,amax,apow,amean,asig,na,fmax,mmf_a0,mmf_struct,mmf_kf, &
          pcore,pmantle,mat_mfr,nm,.true.)
     
     ! ----------------------------------------------------------------------
     ! Write the output
     ! ----------------------------------------------------------------------
     if ((.not. p%scat_ok).and.(.not. quiet)) then
        if (mmfss) then
           write(stde,'("WARNING: opacities OK, but some F_nn,g_asym may not be accurate. lam<=",F10.3)') p%scat_ok_lmin
        else
           write(stde,'("WARNING: opacities OK, but some F_nn,g_asym are set to zero. lam<=",F10.3)') p%scat_ok_lmin
        endif
     endif
     if (justnum .ne. ' ') then
        call write_to_stdout(p,justnum,justnum_angle)
     else
        call write_ascii_file(p,amin,amax,apow,amean,asig,na,lmin,lmax, &
             fmax,mmf_a0,mmf_struct,pcore,pmantle,mat_mfr,mat_nm, &
             radmclbl,write_scatter,for_radmc,.true.)
     endif

     ! Deallocate the particle structure
     do i=1,nlam
        deallocate(p%F(i)%F11,p%F(i)%F12,p%F(i)%F22,p%F(i)%F33,p%F(i)%F34,p%F(i)%F44)
     enddo
     deallocate(p%Kabs,p%Kext,p%Ksca,p%g,p%F,p%testscat)
     
  endif

end program optool

! **** ComputePart, the central routine avaraging properties over sizes

subroutine ComputePart(p,isplit,amin,amax,apow,amean,asig,na,fmax,mmf_a0,mmf_struct,mmf_kf, &
     p_c,p_m,mfrac0,nm,progress)
  ! ----------------------------------------------------------------------
  ! Main routine to compute absorption cross sections and the scattering matrix.
  !
  ! INPUT
  !   amin       Minimum grain size to consider, in microns
  !   amax       Maximum grain size to consider, in microns
  !   apow       The powerlaw exponent for the size distribution, f(a) ~ a^{-apow}
  !   amean      Mean size [um] for log-normal size distribution
  !                  f(a) ~ (1/a) exp(-(log(a/a0)/sig)^2)
  !   asig       Standard deviation for log-normal size distribution
  !   na         The number of grains to consider between amin and amax
  !   fmax       The maximum volume fraction of vacuum for the DHS computations
  !   p_c        The porosity of the core, volume fraction of vacuum
  !   p_m        The porosity of the mantle, if there is one
  !   mfrac0     An array of nm mass fraction for the various materials.
  !   nm        The number of materials, also the size of the array mfrac
  !   progress   When .true. give information about progress
  !
  ! OUTPUT
  !   p          A "particle" structure to return all the information in.
  !              See the module Defs for the definition.
  ! ----------------------------------------------------------------------
  use Defs
  use IOunits
  use omp_lib
  implicit none

  real (kind=dp)                 :: amin,amax,apow   ! min and max grain size, and power law exp
  real (kind=dp)                 :: amean,asig       ! for log-normal size distribution
  real (kind=dp)                 :: fmax             ! maximum fraction of vaccum for DHS
  real (kind=dp)                 :: p_c,p_m          ! porosity, core and mantle

  integer                        :: nm               ! nr of grain materials in a composite grain
  real (kind=dp)                 :: mfrac0(nm)       ! mass fractions, input

  TYPE (PARTICLE)                :: p

  logical                        :: progress

  integer                        :: i,j              ! counters for various loops
  integer                        :: isplit           ! index of the split runs, 0 if not split
  integer                        :: na               ! Number of grains sizes between amin and amax
  integer                        :: nf,if,ifmn       ! Number of DHS volume fractions
  integer                        :: ns,is            ! Number of grains sizes
  integer                        :: ilam,ndone       ! Counter for wavelengths
  integer                        :: err,spheres,toolarge ! Error control for Mie routines

  real (kind=dp)                 :: cext, csca, cabs, dcabs, dcsca
  real (kind=dp)                 :: qext, qsca, qabs, gqsc
  ! Absorption is extinction minus scattering.  When there is hardly
  ! any absorption, that difference is numerical noise and can even be
  ! negative, so we do not let it fall below a fraction of extinction.
  ! The hollow spheres of DHS (DMiLay) and the T-matrix method for
  ! spheroids need a much higher limit than compact spheres (Mie).
  real (kind=dp)                 :: qabsdqext_min = 1d-4      ! the limit for DHS and the T-matrix
  real (kind=dp)                 :: qabsdqext_min_mie = 1d-12 ! the limit for Mie
  real (kind=dp)                 :: qmin                      ! the limit that applies
  integer                        :: nfixed                    ! how often the DHS limit was applied
  logical, save                  :: warned_qabs = .false.     ! say it only once in a run

  real (kind=dp), allocatable    :: f11(:),    f12(:),    f22(:),    f33(:),    f34(:),    f44(:)
  real (kind=dp), allocatable    :: Mief11(:), Mief12(:), Mief22(:), Mief33(:), Mief34(:), Mief44(:)

  real (kind=dp), allocatable    :: mu(:)
  real (kind=dp), allocatable    :: M1(:,:), M2(:,:), S21(:,:), D21(:,:)
  real (kind=dp), allocatable    :: r(:),nr(:)       ! Grain radii and size distribution
  real (kind=dp), allocatable    :: f(:),wf(:)       ! Needed for Gauss-Legendre integration

  real (kind=dp)                 :: rmie, lmie
  real (kind=dp)                 :: e1mie, e2mie
  real (kind=dp)                 :: csmie, cemie, camie
  real (kind=dp)                 :: theta

  real (kind=dp)                 :: aminlog,amaxlog,pow,expo
  real (kind=dp)                 :: rad,r1,rcore
  real (kind=dp)                 :: tot,tot2
  real (kind=dp)                 :: mass,vol,V
  real (kind=dp)                 :: rho_av
  real (kind=dp)                 :: wvno,wvno1

  ! Effective refractive index
  real (kind=dp), allocatable    :: e1blend(:), e2blend(:)
  complex (kind=dp)              :: m,mconj,m_in

  ! MMF variables
  real (kind=dp)                 :: mmf_a0,mmf_struct,mmf_kf
  integer                        :: iqsca,iqcor,iqgeo,nang2,Smat_nbad
  real (kind=dp)                 :: m_mono,m_agg,V_agg,nmono,Dfrac,kfrac
  real (kind=dp)                 :: cext_mmf,csca_mmf,cabs_mmf,mmf_Gsca,factor
  real (kind=dp)                 :: deltaphi
  real (kind=dp), allocatable    :: Smat_mmf(:,:)

  integer ichop
  
  ns     = na    ! number of subgrains to compute

  ! ----------------------------------------------------------------------
  ! Allocate the necessary arrays
  ! ----------------------------------------------------------------------
  allocate(Mief11(nang),Mief12(nang),Mief22(nang),Mief33(nang))
  allocate(Mief34(nang),Mief44(nang))
  allocate(mu(nang),M1(nang,2),M2(nang,2),S21(nang,2),D21(nang,2))
  allocate(Smat_mmf(1:4,1:nang+1))
  
  allocate(f11(nang),f12(nang),f22(nang))
  allocate(f33(nang),f34(nang),f44(nang))

  allocate(e1blend(nlam),e2blend(nlam))

  ! Set the number of f values between 0 and fmax, for DHS
  if (fmax .eq. 0e0) then
     ! DHS is turned off by setting fmax to 0.
     nf   = 1
     ifmn = 1
  else
     nf = 20
     ! ifmn = floor(sqrt(1.d0*nf*(nf+1)*(2*nf+1)/6d0/nf)+.5d0)
     ifmn = 12 ! Since nf is fixed, we can fix ifmn
  endif
  allocate(r(ns),nr(ns))
  allocate(f(nf),wf(nf))

  ! ----------------------------------------------------------------------
  ! Create the size distribution
  ! ----------------------------------------------------------------------
  aminlog = log10(amin)
  amaxlog = log10(amax)
  pow     = -apow

  if (ns.eq.1) then
     ! Just one size
     r(1)  = 10d0**((aminlog+amaxlog)/2d0)
     nr(1) = r(1)**(pow+1d0) ! should be 1/r(1)^3 ???  Not important.
  elseif (sdkind .eq. 'file') then
     ! Read the size distribution from a file
     call read_size_distribution(sdfile,ns,r,nr,ameans_file)
  else
     tot = 0d0
     ! Size distribution
     do is=1,ns
        r(is)=10d0**(aminlog + (amaxlog-aminlog)*real(is-1)/real(ns-1))
        ! Avoid rounding errors at the end points
        if (is.eq.1)  r(is) = amin
        if (is.eq.ns) r(is) = amax
        if ((sdkind.eq.'norm') .or. (sdkind.eq.'lgnm')) then
           ! log-normal or normal size distribution
           if (asig .lt. 0.d0) then      ! Normal distribution
              expo = 0.5*((r(is)-amean)/asig)**2
           else                          ! log-normal distribution
              expo = 0.5*(alog(r(is)/amean)/asig)**2
           endif
           if (expo > 99d0) then
              nr(is) = 0.d0
           else
              nr(is) = exp(-1.0*expo)
           endif
        else
           ! powerlaw size distribution
           nr(is) = r(is)**(pow+1d0)
        endif
        tot=tot+nr(is)*r(is)**3 ! for volume normalization
     enddo
     ! normalize the grain numbers so that the total volume is 1 (atually, 4pi/3)
     do is=1,ns
        nr(is)=1.d0*nr(is)/tot
     enddo
  endif
  if (write_grd .and. (isplit.le.1)) then
     if (.not. quiet) write(stde,'("Writing size distribution to file optool_sd.dat")')
     open(unit=20,file=sdoutfile)
     write(20,'("# Size distribution written by optool, can be read in with -a optool_sd.dat")')
     if (isplit.eq.1) then
        write(20,'("# This is only the first subparticle because of the -d switch")')
     endif
     write(20,'("# First line: Number of grain size bins NA")')
     write(20,'("# Then NA lines with:  agrain[um]  n(a)")')
     write(20,'("#   n(a) is the number of grains in the bin.")')
     write(20,'("#   In a linear grid      (da   =const), this would be n(a) = f(a)*da")')
     write(20,'("#   In a logarithmic grid (dloga=const), this would be n(a) = f(a)*a*dloga.")')
     write(20,'("#   In an arbitrary grid,  just give the number of grains in the bin.")')
     write(20,'("# No normalization is necessary, it is done automatically.")')
     write(20,*) ns
     do is=1,ns
        nr(is)=1.d0*nr(is)/tot
        write(20,'(e18.5,e18.5e4)') r(is),nr(is)
     enddo
     close(unit=20)
  endif
  
  ! ----------------------------------------------------------------------
  ! Mix the materials, to get n and k and the density of the grain
  ! ----------------------------------------------------------------------
  call mix_materials(p_c,p_m,mfrac0,nm,e1blend,e2blend,rho_av)

  ! ----------------------------------------------------------------------
  ! Write the derived n and k to a file, or to STDOUT
  ! ----------------------------------------------------------------------
  if (blendonly) then
     if (.not. quiet) write(stde,'("Writing the blended n and k to optool_mix.lnk")')
     call remove_file_if_exists(mixoutfile)
     open(unit=20,file=mixoutfile)
     write(20,'(i5,f5.2)') nlam,rho_av
     do ilam=1,nlam
        write(20,'(1p,e15.5,1p,e15.5,1p,e15.5)') lam(ilam),e1blend(ilam),e2blend(ilam)
     enddo
     close(unit=20)
  endif
  if (justnum .eq. 'l') then
     write(stde,'(" nlam     rho")')
     write(stde,'("-------------")')
     write(stdo,'(i5,"   ",f5.2)') nlam,rho_av
     write(stde,'("      lam            n              k")')
     write(stde,'("---------------------------------------------")')
     do ilam=1,nlam
        write(stdo,'(1p,e15.5,1p,e15.5,1p,e15.5)') lam(ilam),e1blend(ilam),e2blend(ilam)
     enddo
     stop
  endif

  ! ----------------------------------------------------------------------
  ! Exit if we only had to provide information known during setup
  ! ----------------------------------------------------------------------
    if (write_grd .or. blendonly) then
     write(stde,'("Exiting after writing requested files")')
     stop
  endif
  
  ! ----------------------------------------------------------------------
  ! Check how we are going to average over hollow sphere components
  ! ----------------------------------------------------------------------
  if (nf.gt.1 .and. fmax.gt.0.01e0) then
     ! Get the weights for Gauss-Legendre integration
     call gauss_legendre(0.01d0,fmax,f(1:nf),wf(1:nf),nf)
  else if (fmax.eq.0e0) then
     ! Just a compact sphere, weight is 1
     f(1:nf)  = 0d0
     wf(1:nf) = 1d0/real(nf)
  else
     ! Just one fixed volume fraction of hollow
     f(1)  = fmax
     wf(1) = 1d0
  endif

  ! ----------------------------------------------------------------------
  ! Initialize mu
  ! ----------------------------------------------------------------------
  do j=1,nang/2
     theta = (real(j)-0.5d0)/real(nang/2)*pi/2d0
     mu(j) = cos(theta)
  enddo
  
  ! ----------------------------------------------------------------------
  ! Start the main loop over all wavelengths
  ! ----------------------------------------------------------------------
  ndone = 0; if (progress) call tellertje(ndone,nlam,quiet)
  nfixed = 0
  !$OMP parallel do if (.not. split)                                      &
  !$OMP default(none)                                                     &
  !$OMP private(f11,f12,f22,f33,f34,f44)                                  &
  !$OMP shared(r,lam,nlam,mu,e1blend,e2blend,p,nr,method)                 &
  !$OMP shared(nf,ifmn,ns,p_c,rho_av,wf,f)                                &
  !$OMP shared(split,progress,ndone,nang,chopangle)                       &
  !$OMP shared(quiet,debug,verbose)                                       &
  !$OMP shared(qabsdqext_min,qabsdqext_min_mie,nfixed)                    &
  !$OMP shared(xlim,xlim_dhs,xlim_sph,sph_ba)                             &
  !$OMP shared(stde,stdo,stdi)                                            &
  !$OMP private(r1,is,if,rcore,rad,ichop)                                 &
  !$OMP private(csca,cabs,cext,mass,vol)                                  &
  !$OMP private(cemie,csmie,camie,e1mie,e2mie,rmie,lmie)                  &
  !$OMP private(qabs,qsca,qext,gqsc)                                      &
  !$OMP private(dcsca,dcabs,V)                                            &
  !$OMP private(err,spheres,toolarge,qmin)                                &
  !$OMP private(m1,m2,d21,s21,m,mconj,wvno,wvno1,m_in)                    &
  !$OMP private(Mief11,Mief12,Mief22,Mief33,Mief34,Mief44)                &
  !$OMP private(tot,tot2)                                                 &
  !$OMP shared(mmf_a0,mmf_struct,mmf_kf,mmfss)                            &
  !$OMP private(iqsca,iqcor,iqgeo,nang2)                                  &
  !$OMP private(m_mono,m_agg,V_agg,nmono,Dfrac,kfrac)                     &
  !$OMP private(cext_mmf,csca_mmf,cabs_mmf,mmf_Gsca,factor)               &
  !$OMP private(Smat_mmf,deltaphi,Smat_nbad)                              &
  !$OMP schedule(dynamic,1)
  
  do ilam = 1,nlam

     wvno = 2d0*pi / lam(ilam)
     ! ----------------------------------------------------------------------
     ! Initialize the scattering matrix elements and summing variables
     ! ----------------------------------------------------------------------
     do j=1,nang
        f11(j) = 0d0; f12(j) = 0d0; f22(j) = 0d0
        f33(j) = 0d0; f34(j) = 0d0; f44(j) = 0d0
     enddo
     csca = 0d0; cabs = 0d0; cext = 0d0
     Smat_nbad = 0    ! so far not bad scattering result at this wavelength
     mass = 0d0; vol  = 0d0

     ! ----------------------------------------------------------------------
     ! Start the main loop over all particle sizes
     ! ----------------------------------------------------------------------
     do is=1,ns
        r1       = r(is)
        err      = 0
        spheres  = 0
        toolarge = 0
        if (method .eq. 'DHS') then
           ! ----------------------------------------------------------------------
           ! Start the loop over the DHS f factors
           ! ----------------------------------------------------------------------
           m_in = dcmplx(1d0,0d0)
           do if=1,nf
              if (f(if) .eq. 0d0) then
                 ! solid sphere
                 spheres = 1
              else if (r1*wvno .gt. xlim) then
                 ! Sphere is too large
                 toolarge = 1
              else
                 ! Compute outer and inner radius of hollow sphere
                 rad   = r1 / (1d0-f(if))**(1d0/3d0)
                 rcore = rad*f(if)**(1d0/3d0)
                 ! DMiLay wants the imaginary part negative, this is a specific convention
                 mconj = dcmplx(e1blend(ilam),-e2blend(ilam))
                 ! Limit the wavenumber for DMiLay
                 wvno1 = min(wvno,xlim_dhs/rad)
                 ! Run the DMiLay routine
                 call DMiLay(rcore, rad, wvno1, mconj, m_in, mu, &
                      nang/2, qext, qsca, qabs, gqsc, &
                      m1, m2, s21, d21, nang, err)
              endif
              qmin = qabsdqext_min
              if (err.eq.1 .or. spheres.eq.1 .or. toolarge.eq.1) then
                 qmin = qabsdqext_min_mie
                 ! Here we can do a Mie computation (homogeneous sphere) under
                 ! specific circumstances.
                 !
                 ! 1. If err=1, then DMiLay failed, and we need to replace
                 !    that computation with a Mie Sphere. We will try DHS
                 !    again for the next step in the nf loop.
                 ! 2. If spheres=1, we need only a single Mie sphere for this
                 !    size, because the user said they did not want DHS. nf is
                 !    1, so this is a trivial loop with one round.
                 ! 3. If toolarge=1, we are in a DHS situation, but the grain
                 !    has become so big that we do not want to do the DHS
                 !    computation, because DMiLay becomes unreliable or
                 !    because we want more speed. We run a Mie computation
                 !    instead, but inflate the radius so that it corresponds
                 !    to the average outer radius cross section of the DHS
                 !    series (the DHS spheres become a bit bigger because we
                 !    use the same mass even though we have an empty
                 !    core). Inflating the radius in this way makes for a
                 !    quite smooth transition from the DHS regime. Note that
                 !    we still are in the DHS loop. The Mie computation is
                 !    only done once, but the results persist and are reused
                 !    in every DHS step so that the averaging works fine.
                 if (err.eq.1) then
                    ! Since we had an error, compute compact Mie Sphere
                    ! as a replacement for this step in the DHS sequence
                    rad = r1
                    ! We could inflate, but we do not know if DMiLay failed
                    ! the sphere was too large, or for another reason.
                    ! rad   = r1  / (1d0-f(if))**(1d0/3d0)
                 elseif (spheres.eq.1) then
                    ! The user has asked for Mie theory with compact spheres
                    rad = r1
                 elseif (toolarge.eq.1) then
                    ! Mie with radius resulting in the average geometric
                    ! cross section
                    rad   = r1  / (1d0-f(ifmn))**(1d0/3d0) ! mean cross section radius
                 endif
                 rcore = rad; rmie  = rad; lmie  = lam(ilam)
                 e1mie = e1blend(ilam); e2mie = e2blend(ilam)
                 if (err.eq.1 .or. if.eq.1) then
                    err=0 ! Reset error flag, so we try DHS again for a new f factor
                    if (rmie/lmie.lt.5000d0) then
                       call MeerhoffMie(rmie,lmie,e1mie,e2mie,csmie,cemie, &
                            Mief11,Mief12,Mief33,Mief34,nang)
                    else
                       call MeerhoffMie(rmie,rmie/5000d0,e1mie,e2mie,csmie,cemie, &
                            Mief11,Mief12,Mief33,Mief34,nang)
                    endif
                    Mief34 = - Mief34 ! Flip sign to make sure we follow BH convention
                 endif
                 Mief22 = Mief11; Mief44 = Mief33
              else
                 cemie = qext * pi * rad**2
                 csmie = qsca * pi * rad**2

                 factor= 4d0*pi/csmie/wvno**2 ! <-- changed from 2d0 to 4d0
                 do j=1,nang/2
                    Mief11(j)        = 0.5*(M2(j,1) + M1(j,1)) * factor 
                    Mief12(j)        = 0.5*(M2(j,1) - M1(j,1)) * factor
                    Mief22(j)        = 0.5*(M2(j,1) + M1(j,1)) * factor
                    Mief33(j)        = S21(j,1)                * factor
                    Mief34(j)        = D21(j,1)                * factor
                    Mief44(j)        = S21(j,1)                * factor
                    ! Here we use the assumption that the grid is regular.  An adapted
                    ! grid is not possible if it is not symmetric around pi/2.
                    Mief11(nang-j+1) = 0.5*(M2(j,2) + M1(j,2)) * factor
                    Mief12(nang-j+1) = 0.5*(M2(j,2) - M1(j,2)) * factor
                    Mief22(nang-j+1) = 0.5*(M2(j,2) + M1(j,2)) * factor
                    Mief33(nang-j+1) = S21(j,2)                * factor
                    Mief34(nang-j+1) = D21(j,2)                * factor
                    Mief44(nang-j+1) = S21(j,2)                * factor
                 enddo
              endif    ! (err.eq.1 .or. spheres.eq.1 .or. toolarge.eq.1)
              
              ! Make sure the scattering matrix is properly normalized by
              ! adjusting the forward peak. In principle, the matrix does come
              ! back normalized from the mie routines, but since the forward peak
              ! can be so strong, we are making sure here.
              tot  = 0d0; tot2 = 0d0
              do j=1,nang
                 ! This integration assumes that the grid is regular (linear)
                 tot  = tot +  Mief11(j)*sin(pi*(real(j)-0.5d0)/real(nang))
                 tot2 = tot2 + sin(pi*(real(j)-0.5d0)/real(nang))
              enddo
              ! The light we add or remove here is forward scattered. In
              ! the forward direction, F11=F22=F33=F44 and F12=F34=0, so the
              ! same correction goes into all four diagonal elements.
              tot = (tot2-tot)/sin(pi*(0.5d0)/real(nang))
              if (Mief11(1)+tot .gt. 0d0) then
                 Mief11(1) = Mief11(1) + tot
                 Mief22(1) = Mief22(1) + tot
                 Mief33(1) = Mief33(1) + tot
                 Mief44(1) = Mief44(1) + tot
              else
                 Mief11(1) = 0d0; Mief22(1) = 0d0
                 Mief33(1) = 0d0; Mief44(1) = 0d0
              endif
              
              ! Add this contribution with the proper weights
              do j=1,nang
                 f11(j) = f11(j) + wf(if)*nr(is)*Mief11(j)*csmie
                 f12(j) = f12(j) + wf(if)*nr(is)*Mief12(j)*csmie
                 f22(j) = f22(j) + wf(if)*nr(is)*Mief22(j)*csmie
                 f33(j) = f33(j) + wf(if)*nr(is)*Mief33(j)*csmie
                 f34(j) = f34(j) + wf(if)*nr(is)*Mief34(j)*csmie
                 f44(j) = f44(j) + wf(if)*nr(is)*Mief44(j)*csmie
              enddo
              camie = cemie-csmie
              if (camie .lt. cemie*qmin) then
                 ! Catches the case when there is no absorption
                 ! Also catches the numerical problem with DMiLay,
                 ! where csabs can become negative
                 if (debug) write(stde,*) "WARNING: Fixing too small qabs at lam=",lam(ilam),"a=",r1
                 camie = cemie*qmin
                 cemie = camie+csmie
                 if (qmin .ge. qabsdqext_min) then
                    !$OMP atomic
                    nfixed = nfixed+1
                 endif
              endif
              cext = cext + wf(if)*nr(is)*cemie
              csca = csca + wf(if)*nr(is)*csmie
              cabs = cabs + wf(if)*nr(is)*camie
              mass = mass + wf(if)*nr(is)*rho_av*4d0*pi*r1**3/3d0
              vol  = vol  + wf(if)*nr(is)*4d0*pi*r1**3/3d0
           enddo    ! end loop "nf" over form factors

        else if (method .eq. 'MMF') then

           ! The following computation uses Ryo's memo to derive Df and k0
           ! from the number of monomers and the fillingfactor f = 1-p
           m_mono = 4.*pi/3. * mmf_a0**3 * rho_av
           V_agg  = 4.*pi/3. * r1**3 ! compact volume of the aggregate material
           m_agg  = V_agg * rho_av 
           nmono  = m_agg / m_mono
           if (mmf_struct .gt. 1.) then
              ! mmf_struct is the fractal dimension
              Dfrac = mmf_struct
           else
              ! mmf_struct is the filling factor
              Dfrac  = 3.d0 * alog(nmono) / alog(nmono/mmf_struct)
           endif
           if (mmf_kf .gt. 0.) then
              kfrac = mmf_kf
           else
              kfrac = (5.d0/3.d0)**(Dfrac/2.)
           endif
           if ((ilam.eq.1).and.(verbose)) then
              write(stde,'("a,struct =",1p,2e10.2, "  ==>  N,Df,k=",3e10.3)') r1,mmf_struct,nmono,Dfrac,kfrac
           endif
           iqsca  = 3            ! Selects MMF instead of MF or RGD
           iqcor  = 1            ! Gaussian cutoff of aggregate
           iqgeo  = 3            ! How the the geometric cross section computed
           m      = dcmplx(e1blend(ilam),e2blend(ilam)) ! normal, positive k
           nang2  = int(nang/2)+1 ! This is what meanscat needs as input

           call meanscatt(lam(ilam),mmf_a0,nmono,Dfrac,kfrac,m,iqsca,iqcor,iqgeo,1,nang2,&
                cext_mmf,csca_mmf,cabs_mmf,mmf_Gsca,Smat_mmf,deltaphi)
           if (deltaphi .gt. 1.d0) then
              Smat_nbad = Smat_nbad + 1
           endif

           factor = 4.d0*pi / wvno**2/csca_mmf
           do j=1,nang
              Mief11(j) = 0.5d0*(Smat_mmf(1,j)+Smat_mmf(1,j+1)) * factor
           enddo
           !tot  = 0d0; tot2 = 0d0
           !do j=1,nang
           !   ! This integration assumes that the grid is regular (linear)
           !   !               F11                         sin theta                  d theta
           !   tot  = tot  +  Mief11(j) * sin(pi*(real(j)-0.5d0)/real(nang))  * (pi/dble(nang)) * (2.d0*pi)
           !   tot2 = tot2 +              sin(pi*(real(j)-0.5d0)/real(nang))  * (pi/dble(nang)) * (2.d0*pi)
           !enddo
           ! write(stde,'(1p,"lam,r,err ",3e10.2)') lam(ilam),r(is),(tot-tot2)/tot2
           
           ! Relation between F_ij and S_ij: F = 4 * pi * S / (k^2*Csca)
           ! csca is still needed as weight, will be devided out later
           factor = 4.d0*pi / wvno**2
           do j=1,nang
              f11(j) = f11(j) + nr(is)*0.5d0*(Smat_mmf(1,j)+Smat_mmf(1,j+1)) * factor
              f12(j) = f12(j) + nr(is)*0.5d0*(Smat_mmf(2,j)+Smat_mmf(2,j+1)) * factor
              f22(j) = f22(j) + nr(is)*0.5d0*(Smat_mmf(1,j)+Smat_mmf(1,j+1)) * factor ! F22 = F11
              f33(j) = f33(j) + nr(is)*0.5d0*(Smat_mmf(3,j)+Smat_mmf(3,j+1)) * factor
              f34(j) = f34(j) + nr(is)*0.5d0*(Smat_mmf(4,j)+Smat_mmf(4,j+1)) * factor
              f44(j) = f44(j) + nr(is)*0.5d0*(Smat_mmf(3,j)+Smat_mmf(3,j+1)) * factor ! F44 = F33
           enddo
           cext = cext + nr(is) * cext_mmf
           csca = csca + nr(is) * csca_mmf
           cabs = cabs + nr(is) * cabs_mmf
           mass = mass + nr(is) * m_agg
           vol  = vol  + nr(is) * V_agg
        
        else if (method .eq. 'CDE') then

           V     = 4d0*pi*r1**3/3d0
           vol   = vol  + nr(is)*V
           mass  = mass + nr(is)*rho_av*V
           m     = dcmplx(e1blend(ilam),e2blend(ilam))
           dcabs = 2.d0*wvno*V*aimag(m**2/(m**2-1d0)*log(m**2))
           if (abs(e2blend(ilam)/e1blend(ilam)) .lt. 1d-6) then
              ! Non-absorbing case
              ! print *,"non-absorbing",e1blend(ilam),e2blend(ilam)
              m = dcmplx(real(m),0.d0)
              dcsca = wvno**4*V**2/(3d0*pi) * (m**2-1d0-log(m**2))
           else
              ! Absorbing case
              dcsca = wvno**4*V**2*(abs(m**2-1d0))**2/(3d0*pi*aimag(m**2)) *   &
                   aimag(m**2/(m**2-1d0)*log(m**2))
           endif
           cabs  = cabs + nr(is) *  dcabs
           csca  = csca + nr(is) *        dcsca
           cext  = cext + nr(is) * (dcabs+dcsca)
           if ((is .eq. ns)) then
              ! Final size, cscat is complete at this point
              ! Compute the scattering matrix deep in the Rayleigh limit
              lmie  = lam(ilam); rmie  = lmie/1d3
              e1mie = e1blend(ilam); e2mie = e2blend(ilam)
              call MeerhoffMie(rmie,lmie,e1mie,e2mie,csmie,cemie, &
                   Mief11,Mief12,Mief33,Mief34,nang)
              Mief34 = - Mief34 ! Flip sign to make sure we follow BH convention
              Mief22 = Mief11; Mief44 = Mief33
              do j=1,nang
                 f11(j) = Mief11(j) * csca; f12(j) = Mief12(j) * csca
                 f22(j) = Mief22(j) * csca; f33(j) = Mief33(j) * csca
                 f34(j) = Mief34(j) * csca; f44(j) = Mief44(j) * csca
              enddo
           endif

        else if (method .eq. 'SPH') then

           V     = 4d0*pi*r1**3/3d0   ! r1 is the radius of the sphere with the same volume
           m     = dcmplx(e1blend(ilam),e2blend(ilam))
           call spheroid(r1,lam(ilam),m,sph_ba,cemie,csmie, &
                Mief11,Mief12,Mief22,Mief33,Mief34,Mief44,nang)
           camie = cemie-csmie
           ! The T-matrix method needs the high limit.  Outside its
           ! range, the grain is a dipole or is treated like a sphere,
           ! and both are as accurate as Mie.  See subroutine spheroid.
           if ((abs(sph_ba-1d0) .lt. 1d-6) .or. (r1*wvno*abs(m) .lt. 1d-2) &
                .or. (r1*wvno .ge. xlim_sph)) then
              qmin = qabsdqext_min_mie
           else
              qmin = qabsdqext_min
           endif
           if (camie .lt. cemie*qmin) then
              ! Catches the case when there is no absorption
              camie = cemie*qmin
              cemie = camie+csmie
              if (qmin .ge. qabsdqext_min) then
                 !$OMP atomic
                 nfixed = nfixed+1
              endif
           endif
           do j=1,nang
              f11(j) = f11(j) + nr(is)*Mief11(j)*csmie
              f12(j) = f12(j) + nr(is)*Mief12(j)*csmie
              f22(j) = f22(j) + nr(is)*Mief22(j)*csmie
              f33(j) = f33(j) + nr(is)*Mief33(j)*csmie
              f34(j) = f34(j) + nr(is)*Mief34(j)*csmie
              f44(j) = f44(j) + nr(is)*Mief44(j)*csmie
           enddo
           cext = cext + nr(is)*cemie
           csca = csca + nr(is)*csmie
           cabs = cabs + nr(is)*camie
           mass = mass + nr(is)*rho_av*V
           vol  = vol  + nr(is)*V

        else

           ! This should never happen
           write(stde,*) "ERROR: invalid method ", method
           call stoperror

        endif   ! end of "method" cases
          
     enddo   ! end loop "is" over grain sizes

     ! ----------------------------------------------------------------------
     ! Set the cross sections
     ! ----------------------------------------------------------------------
     if (ilam .eq.1) p%rho  = mass/vol
     ! 10^4 because length units in the computation above were microns
     p%Kext(ilam) = 1d4 * cext / mass
     p%Kabs(ilam) = 1d4 * cabs / mass
     p%Ksca(ilam) = 1d4 * csca / mass

     ! ----------------------------------------------------------------------
     ! Set the elements of the scattering matrix
     ! ----------------------------------------------------------------------
     p%F(ilam)%F11(1:nang) = f11(1:nang)/csca
     p%F(ilam)%F12(1:nang) = f12(1:nang)/csca
     p%F(ilam)%F22(1:nang) = f22(1:nang)/csca
     p%F(ilam)%F33(1:nang) = f33(1:nang)/csca
     p%F(ilam)%F34(1:nang) = f34(1:nang)/csca
     p%F(ilam)%F44(1:nang) = f44(1:nang)/csca
     
     ! ----------------------------------------------------------------------
     ! Chop off forward-scattering peak, adjust the scattering cross section
     ! ----------------------------------------------------------------------
     if (chopangle .gt. 0d0) then
        ! Flatten the peak
        ichop =  int( chopangle / (180.d0/nang) )
        if (ichop .gt. 1) then
           do i=1,ichop
              p%F(ilam)%F11(i) = p%F(ilam)%F11(ichop+1)
              p%F(ilam)%F12(i) = p%F(ilam)%F12(ichop+1)
              p%F(ilam)%F22(i) = p%F(ilam)%F22(ichop+1)
              p%F(ilam)%F33(i) = p%F(ilam)%F33(ichop+1)
              p%F(ilam)%F34(i) = p%F(ilam)%F34(ichop+1)
              p%F(ilam)%F44(i) = p%F(ilam)%F44(ichop+1)
           enddo
        endif
        ! Integrate F11
        tot = 0; tot2 = 0
        do j=1,nang
           !                    F11                         sin theta                  d theta
           tot  = tot  +  p%F(ilam)%F11(j) * (sin(pi*(real(j)-0.5d0)/real(nang))) * (pi/dble(nang)) * (2.d0*pi)
           tot2 = tot2 +                      sin(pi*(real(j)-0.5d0)/real(nang))  * (pi/dble(nang)) * (2.d0*pi)
        enddo
        ! Scale the scattering matrix
        do j=1,nang
           p%F(ilam)%F11(j) = p%F(ilam)%F11(j) * tot2/tot
           p%F(ilam)%F12(j) = p%F(ilam)%F12(j) * tot2/tot
           p%F(ilam)%F22(j) = p%F(ilam)%F22(j) * tot2/tot
           p%F(ilam)%F33(j) = p%F(ilam)%F33(j) * tot2/tot
           p%F(ilam)%F34(j) = p%F(ilam)%F34(j) * tot2/tot
           p%F(ilam)%F44(j) = p%F(ilam)%F44(j) * tot2/tot
        enddo
        ! Scale kappa_scat, and change kappa_ext accordingly
        p%Ksca(ilam) = p%Ksca(ilam) * tot/tot2
        p%Kext(ilam) = p%Ksca(ilam) + p%Kabs(ilam)
        
     endif   ! chopangle .gt. 0

     ! ----------------------------------------------------------------------
     ! Average over angles to compute asymmetry factor g
     ! ----------------------------------------------------------------------
     ! A regular angular grid is assumed for this computation
     tot = 0.0_dp
     p%g(ilam) = 0.d0
     p%testscat(ilam) = .true.
     if (Smat_nbad.gt.0) p%testscat(ilam) = .false.
     do i=1,nang
        p%g(ilam) = p%g(ilam) + p%F(ilam)%F11(i)*cos(pi*(real(i)-0.5d0)/dble(nang)) &
             *sin(pi*(real(i)-0.5d0)/dble(nang))
        tot = tot + p%F(ilam)%F11(i)*sin(pi*(real(i)-0.5d0)/dble(nang))
     enddo
     p%g(ilam) = p%g(ilam)/tot
          
     if ((Smat_nbad .gt. 0) .and. (.not.mmfss)) then
        ! To make sure the user understands, we replace uncertain data with zeros
        p%g(ilam) = 0.d0   ! Set to isotropic scattering.
        do j=1,nang
           p%F(ilam)%F11(j) = 0.d0; p%F(ilam)%F12(j) = 0.d0; p%F(ilam)%F22(j) = 0.d0
           p%F(ilam)%F33(j) = 0.d0; p%F(ilam)%F34(j) = 0.d0; p%F(ilam)%F44(j) = 0.d0
        enddo
     endif
     
     !$OMP atomic
     ndone = ndone+1
     if (progress) call tellertje(ndone,nlam,quiet)

  enddo   ! end loop ilam over wavelength
  !$OMP end parallel DO

  ! Tell the user if absorption was limited from below.  With -d, this
  ! routine runs once for each grain size, say it only once.
  if ((nfixed .gt. 0) .and. (.not. quiet)) then
     !$OMP critical (warn_qabs)
     if (.not. warned_qabs) then
        warned_qabs = .true.
        write(stde,'("WARNING: Absorption is too weak to be computed with this method,")')
        write(stde,'("         for some sizes and wavelengths.  It was set to 1e-4 of the")')
        write(stde,'("         extinction there.  Only -mie can compute absorption that weak,")')
        write(stde,'("         but that is for compact spheres, a different grain shape.")')
     endif
     !$OMP end critical (warn_qabs)
  endif

  ! Check if any g values exactly zero, pointing to issues with the scattering calculations 
  p%scat_ok = .true.
  p%scat_ok_lmin = 0.
  do ilam=1,nlam
     if (.not. p%testscat(ilam)) then
        p%scat_ok = .false.
        p%scat_ok_lmin = lam(ilam)
     endif
  enddo

  deallocate(Mief11,Mief12,Mief22,Mief33,Mief34,Mief44)
  deallocate(mu,M1,M2,S21,D21)
  deallocate(Smat_mmf)
  
  deallocate(f11,f12,f22,f33,f34,f44)

  deallocate(r,nr)
  deallocate(f,wf)

  return
end subroutine ComputePart

!!! **** Effective medium routines

subroutine mix_materials(p_c,p_m,mfrac0,nm,e1blend,e2blend,rho_av)
  ! ----------------------------------------------------------------------
  ! Mix the materials in mat_e1 and mat_e2 at all wavelengths.
  !
  ! INPUT
  !   p_c        The porosity of the core, volume fraction of vacuum
  !   p_m        The porosity of the mantle, if there is one
  !   mfrac0     An array of nm mass fractions for the various materials.
  !   nm         The number of materials
  !
  ! OUTPUT
  !   e1blend, e2blend   n and k of the grain, for each wavelength
  !   rho_av             The density of the grain
  ! ----------------------------------------------------------------------
  use Defs
  implicit none
  integer                        :: nm,im,il
  real (kind=dp)                 :: p_c,p_m          ! porosity, core and mantle
  real (kind=dp)                 :: mfrac0(nm)       ! mass fractions, input
  real (kind=dp)                 :: e1blend(nlam),e2blend(nlam)
  real (kind=dp)                 :: rho_av,rho_core,rho_mantle
  real (kind=dp)                 :: mfrac(nm)        ! mass fractions, modified
  real (kind=dp)                 :: vfrac(nm),vfm(nm)
  real (kind=dp)                 :: rho(nm)          ! specific material densities
  real (kind=dp)                 :: vfrac_mantle     ! volume fraction of mantle
  real (kind=dp)                 :: mfrac_mantle     ! mass   fraction of mantle
  real (kind=dp)                 :: tot,tot2,mtot,vtot
  real (kind=dp)                 :: e1mg,e2mg
  real (kind=dp), allocatable    :: e1(:,:),e2(:,:)
  real (kind=dp), allocatable    :: e1mantle(:),e2mantle(:)
  complex (kind=dp)              :: e_in(nm),e_out

  allocate(e1(nm,nlam),e2(nm,nlam))
  allocate(e1mantle(nlam),e2mantle(nlam))

  ! ----------------------------------------------------------------------
  ! Make copies of arrays and numbers we want to change in this routine
  ! without affecting values in the calling routine
  ! ----------------------------------------------------------------------
  mfrac(1:nm) = mfrac0(1:nm)
  rho(1:nm)   = mat_rho(1:nm)
  
  ! ----------------------------------------------------------------------
  ! Normalize the mass fractions
  ! ----------------------------------------------------------------------
  tot  = 0.0_dp; tot2 = 0.0_dp
  do im=1,nm
     tot = tot + mfrac(im)
     if (mat_loc(im).eq.'mantle') tot2 = tot2 + mfrac(im)
  enddo
  mfrac = mfrac/tot
  mfrac_mantle = tot2/tot

  ! ----------------------------------------------------------------------
  ! Copy the refractory index data for all materials into local arrays
  ! ----------------------------------------------------------------------
  ! We do this, because during mixing we overwrite some of the values
  do im=1,nm
     e1(im,1:nlam)    = mat_e1(im,1:nlam)
     e2(im,1:nlam)    = mat_e2(im,1:nlam)
  enddo

  ! ----------------------------------------------------------------------
  ! Core: Turn mass fractions into volume fractions, compute rho_core
  ! ----------------------------------------------------------------------
  mtot = 0.d0
  vtot = 0.d0
  do im = 1,mat_nmc
     mtot = mtot + mfrac(im)
     vfrac(im) = mfrac(im)/rho(im)
     vtot      = vtot+vfrac(im)
  enddo
  rho_core  = mtot/vtot  ! No porosity included yet, will be done below
  ! Normalize the volume fractions of the core
  vfrac(1:mat_nmc) = vfrac(1:mat_nmc)/vtot
  if (p_c .gt. 0.d0) then
     vfrac(1:mat_nmc) = vfrac(1:mat_nmc)*(1.0_dp-p_c)
     rho_core         = rho_core        *(1.0_dp-p_c)
  endif

  ! ----------------------------------------------------------------------
  ! Mantle: Turn mass fractions into volume fractions, compute rho_mantle
  ! ----------------------------------------------------------------------
  if (mat_nmm .gt. 0) then
     ! we do have mantle stuff
     mtot = 0.d0
     vtot = 0.d0
     do im = mat_nmc+1,nm
        mtot = mtot + mfrac(im)
        vfrac(im) = mfrac(im)/rho(im)
        vtot      = vtot+vfrac(im)
     enddo
     rho_mantle = mtot/vtot  ! No porosity included yet, will be done below
     ! Normalize the volume fractions of the core
     vfrac(mat_nmc+1:nm) = vfrac(mat_nmc+1:nm)/vtot
     if (p_m .gt. 0.d0) then
        vfrac(mat_nmc+1:nm) = vfrac(mat_nmc+1:nm)*(1.0_dp-p_m)
        rho_mantle = rho_mantle *(1.0_dp-p_m)
     endif
  endif

  ! ----------------------------------------------------------------------
  ! Compute the average densities of the whole grain
  ! ----------------------------------------------------------------------

  if (mat_nmm.eq.0) then
     ! No mantle, rho is already correct
     rho_av = rho_core
  else
     ! Compute the valume fraction of the mantle, from the mass fractions.
     !
     ! The following is the solution of these two equations:
     !
     ! 1. rho_av  = rho_c*(1-vfrac_m) + rho_m*vfrac_m
     ! 2. mfrac_m = rho_m*vfrac_m/rho
     !
     ! Given mfrac_m, rho_c, and rho_m, we solve for rho and vfrac_m
     !
     rho_av        = rho_core / (1.d0 + mfrac_mantle*(rho_core/rho_mantle-1.d0))
     vfrac_mantle  = mfrac_mantle * rho_av / rho_mantle
  endif

  ! ----------------------------------------------------------------------
  ! Now do the mixing, for all wavelengths
  ! ----------------------------------------------------------------------

  ! Loop over wavelengths
  do il=1,nlam
     ! ----------------
     ! Core
     ! ----------------
     if (nm.eq.1 .and. p_c.eq.0) then
        ! Solid core, single material, nothing to blend for the core
        e1blend(il) = e1(1,il)
        e2blend(il) = e2(1,il)
     else
        ! Blend the core materials
        do im=1,mat_nmc
           e_in(im) = dcmplx(e1(im,il),e2(im,il))
        enddo
        call Blender_vac(vfrac,mat_nmc,e_in,e_out)
        e1blend(il) = dreal(e_out)
        e2blend(il) = dimag(e_out)
     endif
     ! ----------------
     ! Mantle
     ! ----------------
     if (mat_nmm.gt.0) then
        ! We do have a mantle to add
        if ( (mat_nmm.eq.1) .and. (p_m.eq.0) ) then
           ! No Blending needed inside the mantle - just copy e1 and e2
           ! Since it is onyl one material, we know it is index nm
           e1mantle(il) = e1(nm,il)
           e2mantle(il) = e2(nm,il)
        else
           ! Blend the mantle materials
           do im=1,mat_nmm
              e_in(im) = dcmplx(e1(im+mat_nmc,il),e2(im+mat_nmc,il))
              vfm(im)  = vfrac(im+mat_nmc)
           enddo
           call Blender_vac(vfm,mat_nmm,e_in,e_out)
           e1mantle(il) = dreal(e_out)
           e2mantle(il) = dimag(e_out)
        endif

        ! Now we have the mantle material ready - put it on the core
        call Blender_MG(e1blend(il),e2blend(il),e1mantle(il),e2mantle(il), &
             vfrac_mantle,e1mg,e2mg)
        e1blend(il) = e1mg
        e2blend(il) = e2mg
     endif
  enddo ! end of wavelength loop over il

  deallocate(e1,e2)
  deallocate(e1mantle,e2mantle)
end subroutine mix_materials

subroutine choose_lambda_grid(p_c,p_m,mfrac0,nm)
  ! ----------------------------------------------------------------------
  ! Choose the wavelengths for the automatic grid (nlam=0).
  !
  ! When this routine is called, lam is a very fine grid.  We keep only
  ! the wavelengths needed to sample the features of the mixed material.
  ! A wavelength can go if log-log interpolation between its neighbors
  ! is good enough for n, and for the absorption and the scattering of a
  ! small grain.  There is also a maximum step, because the size of the
  ! grains causes features as well.
  !
  ! INPUT
  !   p_c        The porosity of the core, volume fraction of vacuum
  !   p_m        The porosity of the mantle, if there is one
  !   mfrac0     An array of nm mass fractions for the various materials.
  !   nm         The number of materials
  !
  ! On return, nlam, lam, mat_e1, and mat_e2 are reduced to the new grid.
  ! ----------------------------------------------------------------------
  use Defs
  use IOunits
  implicit none
  integer                        :: nm
  real (kind=dp)                 :: p_c,p_m,mfrac0(nm)
  real (kind=dp)                 :: tol              ! tolerance for the interpolation
  real (kind=dp)                 :: stepmax = 0.12d0 ! maximum step in log(lam)
  integer                        :: nmax    = 1000   ! maximum number of wavelengths
  real (kind=dp), allocatable    :: e1(:),e2(:)      ! n and k of the mixed material
  real (kind=dp), allocatable    :: x(:),y(:,:)      ! what we interpolate, y(x)
  logical, allocatable           :: keep(:)          ! do we need this wavelength?
  logical                        :: done
  integer                        :: il,i,i1,i2,iworst
  real (kind=dp)                 :: rho_av,w,err,errmax
  complex (kind=dp)              :: m,alpha

  allocate(e1(nlam),e2(nlam),x(nlam),y(3,nlam),keep(nlam))

  ! ----------------------------------------------------------------------
  ! Compute the quantities that need to be sampled well
  ! ----------------------------------------------------------------------
  call mix_materials(p_c,p_m,mfrac0,nm,e1,e2,rho_av)
  do il=1,nlam
     m       = dcmplx(e1(il),e2(il))
     alpha   = (m**2-1d0)/(m**2+2d0)                      ! polarizability
     x(il)   = log(lam(il))
     y(1,il) = log(e1(il))
     y(2,il) = log(max(dimag(alpha),1d-30)/lam(il))       ! absorption
     y(3,il) = log(max(abs(alpha)**2,1d-30))              ! scattering
  enddo

  ! ----------------------------------------------------------------------
  ! Start with the end points, and add wavelengths where they are needed
  ! ----------------------------------------------------------------------
  tol = 0.05d0
1 continue
  keep = .false.; keep(1) = .true.; keep(nlam) = .true.
  done = .false.
  do while (.not. done)
     done = .true.
     i1   = 1
     do i2=2,nlam
        if (keep(i2)) then
           ! i1 and i2 are neighbors in the current grid.  Find the point
           ! between them where the interpolation is worst.
           errmax = 0d0
           do il=i1+1,i2-1
              w = (x(il)-x(i1)) / (x(i2)-x(i1))
              do i=1,3
                 err = abs( y(i,il) - (1d0-w)*y(i,i1) - w*y(i,i2) )
                 if (err .gt. errmax) then
                    errmax = err; iworst = il
                 endif
              enddo
           enddo
           if (errmax .gt. log(1d0+tol)) then
              keep(iworst) = .true.
              done = .false.
           else if ((x(i2)-x(i1).gt.stepmax) .and. (i2-i1.gt.1)) then
              keep((i1+i2)/2) = .true.
              done = .false.
           endif
           i1 = i2
        endif
     enddo
  enddo
  if (count(keep) .gt. nmax) then
     ! Probably noise in the data, so we do not try to follow all of it
     tol = tol*1.5d0
     goto 1
  endif
  if ((tol.gt.0.051d0) .and. (.not. quiet)) then
     write(stde,'("WARNING: Too much structure or noise in n and k, tolerance for the")')
     write(stde,'("         automatic wavelength grid increased to ",f5.2)') tol
  endif

  ! ----------------------------------------------------------------------
  ! Move the wavelengths we keep to the beginning of the arrays
  ! ----------------------------------------------------------------------
  i = 0
  do il=1,nlam
     if (keep(il)) then
        i = i+1
        lam(i)         = lam(il)
        mat_e1(1:nm,i) = mat_e1(1:nm,il)
        mat_e2(1:nm,i) = mat_e2(1:nm,il)
     endif
  enddo
  nlam = i
  if (.not. quiet) write(stde,'("Automatic wavelength grid with ",I5," points")') nlam

  deallocate(e1,e2,x,y,keep)
end subroutine choose_lambda_grid

subroutine Blender_vac(abun,nm,e_in,e_out)
  ! ----------------------------------------------------------------------
  ! Blend the materials using the Bruggeman rule.
  ! If the abundances do not add up to 1.0, fill the rest with vacuum.
  ! ----------------------------------------------------------------------
  use IOunits
  implicit none
  integer, parameter :: dp = selected_real_kind(P=15)
  integer            :: nm,j,iter
  real (kind=dp)     :: abun(nm),abunvac
  complex (kind=dp)  :: e_in(nm),e_out,mvac
  complex (kind=dp)  :: mm,m(nm),me,tot

  ! Compute the volume of vacuum, with sanity check
  abunvac = 1.d0 - sum(abun(1:nm))
  mvac = dcmplx(1d0,0d0)
  if (abunvac .lt. 0.d0) then
     if (abs(abunvac).lt.1d-5) then
        ! Just a rounding error, fix it
        abunvac = 0.d0
     else
        ! Abundances have not been normalized properly, this is bad
        write(stde,*) "ERROR: Abundances not normalized in routine blender_vac"
        write(stde,*) abun
        write(stde,*) abunvac
        call stoperror
     endif
  endif

  ! Do the blending iteratively
  mm   = mvac
  m    = e_in
  do iter=1,100
     tot = ((mvac**2-mm**2)/(mvac**2+2d0*mm**2))*abunvac
     do j=1,nm
        tot = tot + ((m(j)**2-mm**2)/(m(j)**2+2d0*mm**2))*abun(j)
     enddo
     me = (2d0*tot+1d0)/(1d0-tot)
     me = mm*cdsqrt(me)
     mm = me       
  enddo
  if ( abs(tot)/abs(mm).gt.1d-6 ) then
     write(stde,*) 'WARNING: Blender might not be converged (mm,tot)',mm,tot
  endif
  e_out = me
end subroutine Blender_vac

subroutine Blender_MG(e1in,e2in,e1in_m,e2in_m,vf_m,e1out,e2out)
  ! 2 component Maxwell-Garnet mixing
  ! vf_m is the volume fration of the mantle material
  use Defs
  implicit none
  real (kind=dp) e1in,e2in,e1out,e2out,e1in_m,e2in_m,vf_m,vf_c
  complex (kind=dp) m1,m2,me,sqme

  m2 = dcmplx(e1in_m,e2in_m) ! mantle = coating material = matrix
  m1 = dcmplx(e1in,e2in)     ! inner core is the "inclusion"
  vf_c = 1.d0-vf_m           ! the volume fraction of the core is 1-vf_m
  
  me = m2**2 * (  (2d0*m2**2 + m1**2 - 2d0*vf_c * (m2**2-m1**2) ) &
       &        / (2d0*m2**2 + m1**2 +     vf_c * (m2**2-m1**2) ) )

  sqme  = cdsqrt(me)
  e1out = dreal(sqme); e2out = dimag(sqme)
end subroutine Blender_MG

subroutine gauss_legendre(x1,x2,x,w,n)
  ! Nodes x and weights w for n-point Gauss-Legendre quadrature on the
  ! interval [x1,x2].  The nodes are the zeros t of the Legendre
  ! polynomial P_n, found with Newton's method starting from the
  ! approximation cos(pi*(i-1/4)/(n+1/2)) (Abramowitz & Stegun 22.16.6).
  ! The weights are 2/((1-t^2) P_n'(t)^2) (Abramowitz & Stegun 25.4.29).
  use Defs
  implicit none
  integer            :: n,i,iter
  integer, parameter :: maxiter = 100
  real (kind=dp)     :: x1,x2,x(n),w(n)
  real (kind=dp)     :: t,dt,pn,dpn,mid,half
  mid  = 0.5d0*(x2+x1)
  half = 0.5d0*(x2-x1)
  ! The nodes are symmetric around zero, so compute only half of them
  do i=1,(n+1)/2
     t = cos(pi*(i-0.25d0)/(n+0.5d0))
     do iter=1,maxiter
        call legendre(t,pn,dpn)
        dt = pn/dpn
        t  = t-dt
        if (abs(dt) .le. 4d0*epsilon(t)) exit
     enddo
     call legendre(t,pn,dpn)
     x(i)     = mid-half*t
     x(n+1-i) = mid+half*t
     w(i)     = 2d0*half/((1d0-t*t)*dpn*dpn)
     w(n+1-i) = w(i)
  enddo
contains
  subroutine legendre(t,pn,dpn)
    ! P_n(t) from the recurrence k P_k = (2k-1) t P_{k-1} - (k-1) P_{k-2},
    ! and the derivative P_n'(t) = n (t P_n - P_{n-1}) / (t^2-1)
    real (kind=dp) :: t,pn,dpn,pk1,pk2
    integer        :: k
    pn  = 1d0
    pk1 = 0d0
    do k=1,n
       pk2 = pk1
       pk1 = pn
       pn  = ((2*k-1)*t*pk1-(k-1)*pk2)/k
    enddo
    dpn = n*(t*pn-pk1)/(t*t-1d0)
  end subroutine legendre
end subroutine gauss_legendre

!!! **** Helper functions and subroutines

function cdlog10(x)
  ! Complex logarith base 10
  implicit none
  complex*16 x, cdlog10
  cdlog10=log(x)/log(10d0)
  return
end function cdlog10

subroutine tellertje(i,n,quiet)
  ! ----------------------------------------------------------------------
  ! Show a progress bar on STDOUT
  ! ----------------------------------------------------------------------
  use IOunits
  implicit none
  integer :: i,n,f,l,ndots,maxdots=20,mindots=5
  logical :: quiet
  ndots = max(mindots,min(n,maxdots))
  if (quiet) then
     ! do nothong
  else if(i.eq.0) then
     do l=1,ndots
        write(stde,'(".",$)')
     enddo
     write(stde,*)
  else
     f = int(dble(ndots)*dble(i)/dble(n))
     if(dble(ndots)*real(i-1)/real(n) .lt. real(f) &
          & .and. dble(ndots)*real(i+1)/real(n).GT.real(f)) then
        write(stde,'(".",$)')
        call flush(6)
     endif
     if(i.eq.n) write(stde,*)
  endif
  return
end subroutine tellertje

function is_file (file)
  ! Throw an error if FILE does not exist
  character*(*) file
  logical is_file
  inquire (file=trim(file),exist=is_file)
end function is_file

subroutine require_file (file)
  ! Throw an error if FILE does not exist
  use IOunits
  character*(*) file
  logical file_exists
  inquire (file=trim(file),exist=file_exists)
  if (.not. file_exists) then
     write(stde,'("ERROR: File ",A, " does not exist")') trim(file)
     call stoperror
  endif
end subroutine require_file

subroutine remove_file_if_exists (file)
  ! Remove FILE if it already exists
  character*(*) file
  logical file_exists
  inquire (file=trim(file),exist=file_exists)
  if (file_exists) then
     open(unit=90,file=trim(file))
     close(unit=90,status='delete')
  endif
end subroutine remove_file_if_exists

function make_file_path(directory,file)
  !
  ! Concatenate directory and file, with sanity checks and fixes
  !
  character*(*) :: directory,file
  character*500 :: dir,make_file_path
  integer l
  dir = trim(directory)
  l = len_trim(dir)
  if (l.gt.1) then
     do while ((l .gt. 1) .and. dir(l:l) .eq. '/')
        dir(l:l) = ' '
        l = len_trim(dir)
     enddo
  endif
  if (dir .eq. '') then
     make_file_path = file
  else
     make_file_path = trim(trim(dir) // '/' // file)
  endif
  return
end function make_file_path

function find_external_lnk(key,path,fetch)
  !
  ! Look for KEY in the index of the external lnk files and return the
  ! path to the file in PATH.  The function value says if the key was
  ! found and the file is there.
  !
  ! The external files are the ones in the git repository
  ! optool-additional-refind-data.  We look for a local copy of it in
  ! the directory given by the environment variable OPTOOL_DATA, or in
  ! ~/.optool if that is not set.  The file lnk_index.txt in that
  ! directory has lines with a key and the path of the file relative
  ! to the directory.  Case does not matter for the key.
  !
  ! With FETCH, the index and the file are downloaded into that
  ! directory if they are not there, and a key that is in the index
  ! but cannot be used is an error.  Without FETCH, nothing is
  ! downloaded and the function only returns .false.
  !
  use IOunits
  implicit none
  character*(*)  :: key
  character*500  :: path
  logical        :: fetch,find_external_lnk
  character*500  :: dir,indexfile,make_file_path,k,p,t
  character*1000 :: line
  character*500  :: lowercase_string
  logical        :: there,looks_like_external_key,external_path_ok
  integer        :: ios

  find_external_lnk = .false.
  path = ' '
  if (key .eq. ' ') return

  call external_data_directory(dir)
  if (dir .eq. ' ') return
  indexfile = make_file_path(dir,'lnk_index.txt')
  inquire (file=trim(indexfile),exist=there)
  if (.not. there) then
     ! Get the index, but only for something that could be a key.  We
     ! do not want to go to the network for every misspelled file name.
     if (.not. (fetch .and. looks_like_external_key(key))) return
     call download_external_data('lnk_index.txt',indexfile,there)
     if (.not. there) return
  endif

  open(unit=91,file=trim(indexfile),status='old',action='read',iostat=ios)
  if (ios .ne. 0) return
  do
     read(91,'(A)',iostat=ios) line
     if (ios .ne. 0) exit
     call split_index_line(line,k,p,t)
     if (k .eq. ' ') cycle
     if (lowercase_string(k) .ne. lowercase_string(key)) cycle
     ! This is the line we are looking for
     close(unit=91)
     ! The index may come from the network, so be careful with the path
     if ((.not. external_path_ok(p)) &
          .or. (len_trim(dir)+len_trim(p)+1 .gt. len(path))) then
        if (fetch) then
           write(stde,'("ERROR: Cannot use the path for key ",A," in ",A)') trim(key),trim(indexfile)
           write(stde,'("       ",A)') trim(p)
           call stoperror
        endif
        return
     endif
     path = make_file_path(dir,trim(p))
     inquire (file=trim(path),exist=there)
     if ((.not. there) .and. fetch) then
        call download_external_data(trim(p),path,there)
        if (.not. there) then
           write(stde,'("ERROR: Key ",A," is in the index ",A)') trim(key),trim(indexfile)
           write(stde,'("       but the file is not there and could not be downloaded:")')
           write(stde,'("       ",A)') trim(path)
           write(stde,'("       You can get all files with")')
           write(stde,'("         git clone https://github.com/cdominik/optool-additional-refind-data")')
           write(stde,'("       and set the environment variable OPTOOL_DATA to that directory.")')
           call stoperror
        endif
     endif
     if (.not. there) then
        path = ' '
        return
     endif
     find_external_lnk = .true.
     return
  enddo
  close(unit=91)
  return
end function find_external_lnk

subroutine list_external_data(pattern)
  !
  ! List the keys for the external lnk files, from the index
  ! lnk_index.txt in the data directory.  This is what the option
  ! -list-data does.  With PATTERN, show only the keys where the key
  ! or the path of the file contains that string, case does not
  ! matter.  The keys are grouped by the directory of the file, which
  ! is named after the paper the data come from.  A star marks the
  ! files that are already here.  Nothing is downloaded.
  !
  use IOunits
  implicit none
  character*(*)  :: pattern
  character*500  :: dir,indexfile,make_file_path,k,p,t,group,lastgroup,pat
  character*500  :: lowercase_string
  character*1000 :: line
  logical        :: there,external_path_ok
  integer        :: ios,l,nkeys,nshown,nhere

  call external_data_directory(dir)
  indexfile = ' '
  there = .false.
  if (dir .ne. ' ') then
     indexfile = make_file_path(dir,'lnk_index.txt')
     inquire (file=trim(indexfile),exist=there)
  endif
  if (.not. there) then
     write(stde,'("ERROR: No list of keys for the additional lnk data.")')
     write(stde,'("       To get it, run: optool -update-data")')
     call stoperror
  endif
  open(unit=91,file=trim(indexfile),status='old',action='read',iostat=ios)
  if (ios .ne. 0) then
     write(stde,'("ERROR: Cannot read ",A)') trim(indexfile)
     call stoperror
  endif
  pat = lowercase_string(pattern)
  nkeys = 0; nshown = 0; nhere = 0; lastgroup = ' '
  do
     read(91,'(A)',iostat=ios) line
     if (ios .ne. 0) exit
     call split_index_line(line,k,p,t)
     if ((k .eq. ' ') .or. (.not. external_path_ok(p))) cycle
     nkeys = nkeys+1
     if (pat .ne. ' ') then
        if ((index(lowercase_string(k),trim(pat)) .eq. 0) .and. &
             (index(lowercase_string(p),trim(pat)) .eq. 0)) cycle
     endif
     ! The group is the directory of the file
     l = index(p,'/')
     if (l .gt. 1) then
        group = p(1:l-1)
     else
        group = '(top directory)'
     endif
     if (group .ne. lastgroup) then
        if (nshown .gt. 0) write(stdo,'("")')
        write(stdo,'(A)') trim(group)
        lastgroup = group
     endif
     nshown = nshown+1
     inquire (file=trim(make_file_path(dir,trim(p))),exist=there)
     if (there) then
        nhere = nhere+1
        write(stdo,'("  * ",A)') trim(k)
     else
        write(stdo,'("    ",A)') trim(k)
     endif
  enddo
  close(unit=91)
  if (nshown .gt. 0) write(stdo,'("")')
  if (pat .ne. ' ') then
     write(stdo,'(I0," of ",I0," keys contain """,A,""".")') nshown,nkeys,trim(pattern)
  else
     write(stdo,'(I0," keys.")') nkeys
  endif
  if (nshown .gt. 0) then
     write(stdo,'("* = the file is here (",I0,"). Others are downloaded when they are used.")') nhere
     write(stdo,'("List from ",A)') trim(indexfile)
  endif
end subroutine list_external_data

subroutine hint_external_data()
  ! Below the list of built-in materials, say that there is more.
  use IOunits
  implicit none
  character*500  :: dir,indexfile,make_file_path,k,p,t
  character*1000 :: line
  logical        :: there
  integer        :: ios,nkeys
  call external_data_directory(dir)
  if (dir .eq. ' ') return
  indexfile = make_file_path(dir,'lnk_index.txt')
  inquire (file=trim(indexfile),exist=there)
  if (.not. there) then
     write(stdo,'("More materials: optool -update-data gets a list of keys for additional data.")')
     return
  endif
  open(unit=91,file=trim(indexfile),status='old',action='read',iostat=ios)
  if (ios .ne. 0) return
  nkeys = 0
  do
     read(91,'(A)',iostat=ios) line
     if (ios .ne. 0) exit
     call split_index_line(line,k,p,t)
     if (k .ne. ' ') nkeys = nkeys+1
  enddo
  close(unit=91)
  write(stdo,'("More materials: optool -list-data [PATTERN] shows ",I0," keys for additional data.")') nkeys
end subroutine hint_external_data

subroutine external_data_directory(dir)
  ! Return in DIR the directory with the external lnk files: the one
  ! named by the environment variable OPTOOL_DATA, or ~/.optool.
  ! DIR is empty if neither can be found.
  implicit none
  character*500 :: dir,home,make_file_path
  call getenv('OPTOOL_DATA',dir)
  if (dir .eq. ' ') then
     call getenv('HOME',home)
     if (home .ne. ' ') dir = make_file_path(home,'.optool')
  endif
end subroutine external_data_directory

subroutine split_index_line(line,key,path,version)
  ! Split a line of the index of the external lnk files into the key,
  ! the path of the file, and the version of the file.  The version is
  ! empty in an index written before optool 2.3.  KEY is empty for a
  ! comment or an empty line.
  implicit none
  character*(*)  :: line,key,path,version
  character*1000 :: rest
  integer        :: l
  key = ' '; path = ' '; version = ' '
  rest = adjustl(line)
  if ((rest .eq. ' ') .or. (rest(1:1) .eq. '#')) return
  l = index(rest,' ')
  key  = rest(1:l-1)
  rest = adjustl(rest(l:))
  if (rest .eq. ' ') return
  l = index(rest,' ')
  path = rest(1:l-1)
  rest = adjustl(rest(l:))
  if (rest .eq. ' ') return
  l = index(rest,' ')
  version = rest(1:l-1)
end subroutine split_index_line

function external_path_ok(p)
  ! Check the path of a file in the index of the external lnk files.
  ! The index may come from the network, and the path is used for a
  ! file name and in a URL.
  implicit none
  character*(*) :: p
  logical       :: external_path_ok
  external_path_ok = .not. ( &
       (verify(trim(p),'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ' &
       // '0123456789-_+=:./') .ne. 0) .or. (index(p,'..') .ne. 0) &
       .or. (p(1:1) .eq. '/') .or. (p(1:1) .eq. '-') .or. (p .eq. ' '))
end function external_path_ok

subroutine update_external_data(force)
  !
  ! Download the current index of the external lnk files into the
  ! directory where optool looks for these files, and bring the lnk
  ! files that are already in that directory up to date.  This is
  ! what the option -update-data does.  Other lnk files are downloaded
  ! when they are used.
  !
  ! The index has a version for each file.  A file that is here is
  ! downloaded again if its version in the new index differs from the
  ! one in the old index, or if the old version is not known.  If the
  ! content did change, the old file is kept with .old added to the
  ! name.  The new index is put into place only when all of this
  ! worked, so that after a failure, the next run tries again.
  !
  ! With FORCE, all lnk files that are here are downloaded again, also
  ! the ones for which the version has not changed.
  !
  use IOunits
  implicit none
  character*500  :: dir,indexfile,newindex,make_file_path
  character*500  :: k,p,t,path,newfile
  character*500, allocatable :: oldpath(:),oldversion(:)
  character*1000 :: line
  character*4000 :: cmd
  logical        :: force,ok,there,known,external_path_ok
  integer        :: n,ios,nold,nnew,i,stat,cstat,nupdated,nchecked,nfailed

  call external_data_directory(dir)
  if (dir .eq. ' ') then
     write(stde,'("ERROR: No directory for the data. Set the environment variable OPTOOL_DATA")')
     call stoperror
  endif
  ! In a clone of the repository, git has to do this.
  inquire (file=trim(make_file_path(dir,'.git/HEAD')),exist=there)
  if (there) then
     write(stde,'("ERROR: ",A," is a git repository.")') trim(dir)
     write(stde,'("       Update it with   git pull")')
     call stoperror
  endif
  indexfile = make_file_path(dir,'lnk_index.txt')
  newindex  = trim(indexfile) // '.new'

  ! Remember the files and versions in the index we have now
  nold = 0
  do i=1,2
     ! First count the lines, then read them
     if (i .eq. 2) allocate(oldpath(nold+1),oldversion(nold+1))
     n = 0
     open(unit=91,file=trim(indexfile),status='old',action='read',iostat=ios)
     do while (ios .eq. 0)
        read(91,'(A)',iostat=ios) line
        if (ios .ne. 0) exit
        call split_index_line(line,k,p,t)
        if (k .eq. ' ') cycle
        n = n+1
        if (i .eq. 2) then
           oldpath(n) = p; oldversion(n) = t
        endif
     enddo
     close(unit=91,iostat=ios)
     nold = n
  enddo

  call download_external_data('lnk_index.txt',newindex,ok)
  if (.not. ok) then
     write(stde,'("ERROR: Could not download the list of keys to ",A)') trim(indexfile)
     call stoperror
  endif

  ! Go through the new index, and look at the files that are here
  nnew = 0; nupdated = 0; nchecked = 0; nfailed = 0
  open(unit=91,file=trim(newindex),status='old',action='read',iostat=ios)
  do while (ios .eq. 0)
     read(91,'(A)',iostat=ios) line
     if (ios .ne. 0) exit
     call split_index_line(line,k,p,t)
     if (k .eq. ' ') cycle
     nnew = nnew+1
     ! Is this file in the old index, and with which version?
     known = .false.
     do i=1,nold
        if (oldpath(i) .eq. p) then
           known = (oldversion(i) .ne. ' ') .and. (oldversion(i) .eq. t)
           oldpath(i) = ' '      ! still in the index
           exit
        endif
     enddo
     if (known .and. (.not. force)) cycle
     if (.not. external_path_ok(p)) cycle
     if (len_trim(dir)+len_trim(p)+5 .gt. len(path)) cycle
     path = make_file_path(dir,trim(p))
     inquire (file=trim(path),exist=there)
     if (.not. there) cycle
     ! We have this file, and it may have changed.  Get it again.
     nchecked = nchecked+1
     newfile  = trim(path) // '.new'
     call download_external_data(trim(p),newfile,ok)
     if (.not. ok) then
        nfailed = nfailed+1
        write(stde,'("WARNING: Could not download ",A)') trim(p)
        cycle
     endif
     ! Exit status 0: same content.  3: the file was replaced.
     cmd = "if cmp -s '" // trim(path) // "' '" // trim(newfile) // "'; then " &
          // "rm -f '" // trim(newfile) // "'; else " &
          // "mv -f '" // trim(path) // "' '" // trim(path) // ".old' && " &
          // "mv -f '" // trim(newfile) // "' '" // trim(path) // "' && exit 3; exit 1; fi"
     stat = 1; cstat = 1
     call execute_command_line(trim(cmd),exitstat=stat,cmdstat=cstat)
     if ((cstat .eq. 0) .and. (stat .eq. 3)) then
        nupdated = nupdated+1
        write(stdo,'("Updated ",A)') trim(path)
        write(stdo,'("   The old file is kept as ",A,".old")') trim(path)
     else if ((cstat .ne. 0) .or. (stat .ne. 0)) then
        nfailed = nfailed+1
        write(stde,'("WARNING: Could not replace ",A)') trim(path)
     endif
  enddo
  close(unit=91)

  ! Files of the old index that are not in the new one
  do i=1,nold
     if ((oldpath(i) .eq. ' ') .or. (.not. external_path_ok(oldpath(i)))) cycle
     if (len_trim(dir)+len_trim(oldpath(i))+1 .gt. len(path)) cycle
     path = make_file_path(dir,trim(oldpath(i)))
     inquire (file=trim(path),exist=there)
     if (there) write(stdo,'("No longer in the list, but the file is still here: ",A)') trim(path)
  enddo
  deallocate(oldpath,oldversion)

  if (nfailed .gt. 0) then
     cmd = "rm -f '" // trim(newindex) // "'"
     call execute_command_line(trim(cmd),exitstat=stat,cmdstat=cstat)
     write(stde,'("ERROR: Not all files could be updated (",I0," failed), so the list of")') nfailed
     write(stde,'("       keys is still the old one.  Try again later.")')
     call stoperror
  endif
  cmd = "mv -f '" // trim(newindex) // "' '" // trim(indexfile) // "'"
  stat = 1; cstat = 1
  call execute_command_line(trim(cmd),exitstat=stat,cmdstat=cstat)
  if ((stat .ne. 0) .or. (cstat .ne. 0)) then
     write(stde,'("ERROR: Could not write ",A)') trim(indexfile)
     call stoperror
  endif
  write(stdo,'(I0," keys for external lnk files are now in ",A)') nnew,trim(indexfile)
  if (nchecked .gt. 0) then
     write(stdo,'("Checked the lnk files that are here: ",I0," downloaded again, ",I0," had changed.")') &
          nchecked,nupdated
  endif
end subroutine update_external_data

function looks_like_external_key(name)
  ! Check if NAME starts like the key of an external lnk file, with
  ! author and year of a paper:  demyk2022-...
  implicit none
  character*(*) :: name
  logical       :: looks_like_external_key
  integer       :: l,n
  looks_like_external_key = .false.
  if (index(name,'/') .ne. 0) return
  l = index(name,'-')
  if (l .lt. 6) return
  if (len_trim(name) .le. l) return
  ! An optional letter after the year, like in 2017a
  n = l-1
  if (verify(name(n:n),'abcdefghijklmnopqrstuvwxyz') .eq. 0) n = n-1
  if (n .lt. 5) return
  if (verify(name(n-3:n),'0123456789') .ne. 0) return
  if (verify(name(1:n-4),'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ') .ne. 0) return
  looks_like_external_key = .true.
end function looks_like_external_key

subroutine download_external_data(relpath,dest,ok)
  !
  ! Download the file RELPATH of the repository with the external lnk
  ! files, and store it as DEST.  OK says if DEST is there afterwards.
  !
  ! The files come from the URL in the environment variable
  ! OPTOOL_DATA_URL, to which RELPATH is appended.  The default is the
  ! main branch of optool-additional-refind-data on GitHub.  Set the
  ! variable to "none" to turn downloading off.
  !
  ! We use curl for this, and a shell to run it.  The download goes to
  ! a temporary file first, so that an interrupted download, or two
  ! optool processes that get the same file, do not leave a broken file.
  !
  use Defs
  use IOunits
  implicit none
  character*(*)  :: relpath,dest
  logical        :: ok
  character*500  :: base
  character*1500 :: url
  character*4000 :: cmd
  character*3    :: hex
  integer        :: i,l,stat,cstat

  ok = .false.
  call getenv('OPTOOL_DATA_URL',base)
  if (base .eq. ' ') base = 'https://raw.githubusercontent.com/cdominik/optool-additional-refind-data/main'
  if (base .eq. 'none') return
  l = len_trim(base)
  do while ((l .gt. 1) .and. (base(l:l) .eq. '/'))
     base(l:l) = ' '; l = l-1
  enddo
  ! These go into a shell command, in single quotes
  if ((index(trim(base),"'") .ne. 0) .or. (index(trim(dest),"'") .ne. 0)) then
     write(stde,'("WARNING: No download, there is a quote character in ",A," or ",A)') trim(base),trim(dest)
     return
  endif
  if (base(1:1) .eq. '-') return

  ! The URL, with special characters in the path encoded
  url = trim(base) // '/'
  l   = len_trim(url)
  do i=1,len_trim(relpath)
     if (l+3 .gt. len(url)) return
     if (verify(relpath(i:i),'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ' &
          // '0123456789-_./') .eq. 0) then
        url(l+1:l+1) = relpath(i:i); l = l+1
     else
        write(hex,'("%",Z2.2)') iachar(relpath(i:i))
        url(l+1:l+3) = hex; l = l+3
     endif
  enddo

  i = index(trim(dest),'/',back=.true.)
  if (i .le. 1) return
  if (.not. quiet) write(stde,'("Downloading ",A)') trim(url)
  cmd = "t='" // trim(dest) // "'.part.$$; mkdir -p '" // dest(1:i-1) // "' && " &
       // "curl -fsSL --connect-timeout 10 --max-time 300 -o ""$t"" '" // trim(url) // "' && " &
       // "mv ""$t"" '" // trim(dest) // "' || { rm -f ""$t""; exit 1; }"
  stat = 1; cstat = 1
  call execute_command_line(trim(cmd),exitstat=stat,cmdstat=cstat)
  inquire (file=trim(dest),exist=ok)
  ! DEST may be an older copy, so look at how the command went as well
  ok = ok .and. (stat .eq. 0) .and. (cstat .eq. 0)
  if ((.not. ok) .and. (.not. quiet)) then
     write(stde,'("WARNING: Download failed.  Set OPTOOL_DATA_URL=none to turn downloading off.")')
  endif
end subroutine download_external_data

function lowercase_string(string)
  ! Return STRING with the letters A-Z converted to lower case
  implicit none
  character*(*) :: string
  character*500 :: lowercase_string
  integer i,c
  lowercase_string = string
  do i=1,len_trim(lowercase_string)
     c = iachar(lowercase_string(i:i))
     if ((c .ge. 65) .and. (c .le. 90)) lowercase_string(i:i) = achar(c+32)
  enddo
end function lowercase_string

subroutine make_directory(dir)
  !
  ! Check if directory exists.  If not, create it.
  !
  use IOunits
  character*(*) dir
  character*1100 qdir
  logical dir_e
  inquire(file=dir, exist=dir_e)
  if (.not. dir_e) then
     write(stde,*) 'Creating directory: ',trim(dir)
     ! The name goes to the shell: quote it, so that a space or another
     ! special character in it is part of the name and nothing else
     call shell_quote(dir,qdir)
     call system('mkdir -p '//trim(qdir))
  endif
end subroutine make_directory

subroutine shell_quote(s,q)
  !
  ! Put the string S into single quotes for use in a shell command, in Q.
  ! A single quote inside S is written as '\'' (close the quotes, a quote
  ! by itself, open them again).  Q must be long enough: len_trim(s)+2,
  ! and 3 more for every single quote in S; what does not fit is cut off.
  !
  implicit none
  character*(*) s,q
  integer i,n
  q = "'"
  n = 1
  do i=1,len_trim(s)
     if (s(i:i).eq."'") then
        q(n+1:) = "'"//achar(92)//"''"
        n = n+4
     else
        q(n+1:n+1) = s(i:i)
        n = n+1
     endif
  enddo
  q(n+1:) = "'"
end subroutine shell_quote

!!! **** Extended command line argument syntax support

function arg_is_present(i)
  ! Check if command line argument is present.
  implicit none
  integer i
  logical arg_is_present
  character*2 :: value
  call getarg(i,value)
  arg_is_present = (.not. (value .eq. ''))
end function arg_is_present

function arg_is_switch(i)
  ! Check if command line argument is a switch. That means that
  ! the arg is there, starts with dash, followed by a letter
  implicit none
  integer i
  logical arg_is_switch
  character*2 :: value
  call getarg(i,value)
  if ( (len_trim(value).ge.2) &
       .and. (value(1:1).eq.'-') &
       .and. ( ((value(2:2).ge.'a') .and. (value(2:2).le.'z')) &
       .or.    ((value(2:2).ge.'A') .and. (value(2:2).le.'Z')) ) ) then
     arg_is_switch = .true.
  else
     arg_is_switch = .false.
  endif
end function arg_is_switch

function arg_is_value(i)
  ! Check if command line argument is a value as oposed to being
  ! a switch. That means the arg is there, and it is not a switch
  implicit none
  integer i
  logical arg_is_value,arg_is_switch
  character*2 :: value
  call getarg(i,value)
  if ((value.eq.'') .or. arg_is_switch(i)) then
     arg_is_value = .false.
  else
     arg_is_value = .true.
  endif
end function arg_is_value

function arg_is_number(i)
  ! Check if command line arg i seems to be a single number or
  ! a colon-separaged list of several numbers.  This is not
  ! a perfect check, but good enough for this application.
  implicit none
  integer i
  logical arg_is_number,string_starts_like_number
  character*100 :: value
  call getarg(i,value)
  arg_is_number = (string_starts_like_number(value).and. (verify(trim(value),'-+.1234567890eE:').eq.0))
end function arg_is_number

function arg_is_1_number(i)
  ! Check if command line arg i is a single number
  implicit none
  integer i
  logical arg_is_1_number,string_is_number
  character*100 :: value
  call getarg(i,value)
  arg_is_1_number = (string_is_number(trim(value)))
end function arg_is_1_number

function arg_is_n_numbers(i,n)
  ! Check if command line arg i is a colon separaged
  ! list of N numbers.  N may be 1, then there should be
  ! no colons.
  implicit none
  integer i,n
  logical arg_is_n_numbers,string_is_n_numbers
  character*100 :: value
  call getarg(i,value)
  arg_is_n_numbers = (string_is_n_numbers(trim(value),n))
end function arg_is_n_numbers

function count_colons(s)
  ! Count the number of colons in string
  implicit none
  integer in
  integer count_colons
  character*(*) :: s
  character*100 :: s1
  s1 = trim(s)
  count_colons = 0
1 in = index(s1,':')
  if (in.gt.0) then
     count_colons = count_colons+1
     s1 = s1(in+1:)
     goto 1
  endif
end function count_colons

function string_is_number(s)
  ! Check if string S is a number
  implicit none
  logical string_is_number,string_starts_like_number
  character*(*) :: s
  string_is_number = (string_starts_like_number(s) .and. (verify(trim(s),'-+1234567890eE.').eq.0))
end function string_is_number

function string_is_n_numbers(s,n)
  ! Check if string S is a colon separated list of N numbers.
  ! N may be 1.
  implicit none
  integer n,count_colons
  logical string_is_n_numbers,string_starts_like_number
  character*(*) :: s
  string_is_n_numbers = (string_starts_like_number(s) &
       .and. (verify(trim(s),'-+.1234567890eE:').eq.0) &
       .and. (count_colons(s).eq.n-1))
end function string_is_n_numbers

function string_starts_like_number(s)
  ! Check if string S starts like a number, so if it starts
  ! with [0-9] or .[0-9] or -[0-9] or -.[0-9] or +[0-9] or +.[0-9]

  ! Note that this will also return .true. if there is some
  ! garbage after it. It will also return true for something
  ! like -0garbage or .9garbage . Importantly, it will return
  ! .true. for colon-separated lists of numbers which are
  ! used as argments for special cases in the command line.

  implicit none
  integer ic
  logical string_starts_like_number
  character*3 :: s3
  character*(*) :: s
  s3 = s
  string_starts_like_number = .false.
  ic = 1
  if (len_trim(s3).gt.0) then
     if (len_trim(s3).eq.2) then
        if ((s3(ic:ic).eq.'-') .or. (s3(ic:ic).eq.'+') .or. (s3(ic:ic).eq.'.')) ic = 2
     else ! 3 chars at least
        if (s3(ic:ic).eq.'-') ic = ic+1
        if (s3(ic:ic).eq.'+') ic = ic+1
        if (s3(ic:ic).eq.'.') ic = ic+1
     endif
     string_starts_like_number = ((s3(ic:ic).ge.'0') .and. (s3(ic:ic).le.'9'))
  endif
end function string_starts_like_number

subroutine uread(string,var)
  ! Extract a number from STRING.  Split off a unit specified
  ! after `*' or `/' and use that unit to convert the value
  ! into microns. Available units include units of length,
  ! frequencies (which will be converted to wavelengths) and
  ! wave numbers.
  ! This is a somewhat unusual way to deal with things, but it
  ! is actually very helpful for (radio) astronomers and
  ! molecular specroscopists.
  use defs
  use IOunits
  implicit none
  integer iu
  real (kind=dp) :: var
  character*(*)  :: string
  character*30   :: num,unit
  iu = scan(string,"*/")
  if (iu .eq. 0) then
     ! no unit specified
     read(string,*) var
  else
     num = string(1:iu-1)
     unit = string(iu:len(string))
     read(num,*) var
     select case(trim(unit))
     case('*MHz','*mhz');   var = clight/(1d6*var)  * 1d4
     case('*GHz','*ghz');   var = clight/(1d9*var)  * 1d4
     case('*THz','*thz');   var = clight/(1d12*var) * 1d4
     case('*cm-1','/cm');   var = 1.d0/var          * 1d4
     case('*m');            var = var*100d0         * 1d4
     case('*dm');           var = var*10d0          * 1d4
     case('*cm');           var = var               * 1d4
     case('*mm');           var = var/1d1           * 1d4
     case('*um','*micron'); var = var/1d4           * 1d4
     case('*nm');           var = var/1d7           * 1d4
     case default
        write(stde,*) "ERROR: invalid unit: ",trim(unit)
        call stoperror
     endselect
  endif
end subroutine uread

subroutine write_command_line(unit,width,leader)
  implicit none
  integer :: unit,i,width,lout,ltmp
  character*1000 :: out,tmp
  character*(*) :: leader
  i=0
  out = trim(leader) // " Command:"
  call getarg(i,tmp)
  do while(tmp.ne.' ')
     lout = len(trim(out))
     ltmp = len(trim(tmp))
     if ((lout+ltmp+3) .gt. width) then
        write(unit,'(A)') trim(out) // ' \'    ! ' for font lock
        out = trim(leader) // "   " // trim(tmp)
     else
        out = trim(out) // " " // trim(tmp)
     endif
     i=i+1
     call getarg(i,tmp)
  enddo
  write(unit,'(A)') trim(out)
end subroutine write_command_line

subroutine run_optool2tex()
  implicit none
  integer i
  character*1000 :: cmd,tmp
  character*1100 :: qtmp
  i=1
  cmd = "./optool2tex"
  call getarg(i,tmp)
  do while(tmp.ne.' ')
     call shell_quote(tmp,qtmp)
     cmd = trim(cmd) // " " // trim(qtmp)
     i=i+1
     call getarg(i,tmp)
  enddo
  call execute_command_line(trim(cmd))
end subroutine run_optool2tex

!!! **** Reading files and checking for some consistency

function count_words (string)
  !
  ! Count the whitespace-separated words in STRING. The separator can
  ! be an arbitrary number of space, tab, or newline characters
  !
  character*(*) :: string
  character*(30) :: s
  integer i, count_words
  logical :: in_space=.false.
  s = trim(string) // ' '
  count_words = 0
  if (.not. (s.eq.'')) then
     count_words = 1
     do i=1,len_trim(s)
        if ((s(i:i).eq.' ') .or. (s(i:i).eq.'	') .or. (s(i:i).eq.NEW_LINE('A'))) then
           if (.not.in_space) then
              in_space = .true.
              count_words = count_words+1
           endif
        else
           if (in_space) then
              in_space = .false.
           endif
        endif
     enddo
  endif
end function count_words

function count_numbers (string)
  !
  ! Count the whitespace-separated words in STRING that look like numbers.
  ! Stop whenever something does not look like a number.
  ! This can be fooled by something like "-e" of "72e34.5", but
  ! otherwise it does a decent job
  !
  implicit none
  character*(*) :: string
  character*(100) :: s
  integer i, count_numbers
  logical :: in_space=.false.
  s = trim(string) // '  '
  count_numbers = 0
  if ((.not. (s.eq.'')) .and. (verify(s(1:1),'0123456789-+eE.').eq.0)) then
     do i=2,len_trim(s)+2
        if ((s(i:i).eq.' ') .or. (s(i:i).eq.'	') .or. (s(i:i).eq.NEW_LINE('A'))) then
           if (.not.in_space) then
              in_space = .true.
              count_numbers = count_numbers+1
           endif
        else
           if (in_space) then
              in_space = .false.
              if (verify(s(i:i),'0123456789-+.').gt.0) goto 1
           endif
           if (verify(s(i:i),'0123456789-+eE.').gt.0) goto 1
        endif
     enddo
  endif
1 continue
end function count_numbers

function count_data_lines (file)
  ! Count the data lines in this file.
  ! We skip over comment lines at the beginning of that file.
  ! The first empty line marks the end of the data.
  character*(*)   :: file
  character*(500) :: line
  integer n,count_data_lines
  open(99,file=trim(file))
1 continue
  read(99,'(A)') line
  line = trim(adjustl(line))
  ! Skip commented lines at the beginning of the file
  if (line(1:1).eq.'#' .or. line(1:1).eq.'!' .or. line(1:1).eq.'*') goto 1
  ! OK, here we have the first real line
  n = 1
2 continue
  read(99,'(A)',end=3) line
  if (line .eq. '') goto 3
  n=n+1
  goto 2
3 continue
  close(99)
  count_data_lines = n
end function count_data_lines

subroutine checkout_sdfile (file,amin,amax,na)
  ! Return the number of bins and the minimum and maximum grain size
  ! the size distribution file FILE
  implicit none
  integer, parameter     :: dp = selected_real_kind(P=15)
  character*(*)   :: file
  character*(500) :: line
  real (kind=dp) amin,amax,a
  integer na,i
  open(99,file=trim(file))
1 continue
  read(99,'(A)') line
  line = trim(adjustl(line))
  ! Skip commented lines at the beginning of the file
  if (line(1:1).eq.'#' .or. line(1:1).eq.'!' .or. line(1:1).eq.'*') goto 1
  ! OK, here we have the first real line
  read(line,*) na
  amin =  1e99
  amax = -1e99
  do i=1,na
     read(99,*) a
     amin = min(a,amin)
     amax = max(a,amax)
  enddo
  close(99)
end subroutine checkout_sdfile

subroutine read_size_distribution(file,na,r,nr,sdmns)
  ! Read a size distribution file FILE, of which we already
  ! know (and will double-check) that there are NA lines of data.
  ! Return the size grid R and the number NR of particles in each bin.
  ! Also, compute the moments <a>, sqrt(<a**2>), and (<a**3>)**(1/3)
  ! and return them in SDMNS
  use IOunits
  implicit none
  integer, parameter     :: dp = selected_real_kind(P=15)
  character*(*)   :: file
  character*(500) :: line
  real (kind=dp)  :: r(na),nr(na),sdmns(3),totn,tot(3)
  integer i, idum, na
  open(99,file=trim(file))
1 continue
  read(99,'(A)') line
  line = trim(adjustl(line))
  ! Skip commented lines at the beginning of the file
  if (line(1:1).eq.'#' .or. line(1:1).eq.'!' .or. line(1:1).eq.'*') goto 1
  ! OK, here we have the first real line
  read(line,*) idum
  if (idum.ne.na) then
     close(99)
     write(stde,*) "Error: inconsistent number of size bins in file ", file
     call stoperror
  endif
  tot(1)=0.d0; tot(2)=0.d0; tot(3)=0.d0; totn=0.d0
  do i=1,na
     read(99,*) r(i),nr(i)
     totn   = totn+nr(i)
     tot(1) = tot(1)+nr(i)*r(i)
     tot(2) = tot(2)+nr(i)*r(i)**2
     tot(3) = tot(3)+nr(i)*r(i)**3
  enddo
  close(99)
  sdmns(1) = tot(1)/totn
  sdmns(2) = (tot(2)/totn)**(0.5d0)
  sdmns(3) = (tot(3)/totn)**(1.d0/3.d0)
end subroutine read_size_distribution

subroutine read_lambda_grid(file)
  ! Read the lambda grid from a file.
  ! The file can start with comment lines (* or ! or #).
  ! First non-comment line needs to have the number of lines as first number
  ! The rest should be lines where lambda is always the first value.
  ! For example, an lnk file would work.
  use Defs
  implicit none
  integer i
  character*(*) file
  character*(500) line
  call require_file(file)
  open(99,file=file)
1 continue
  read(99,'(A)') line
  line = trim(adjustl(line))
  ! Skip commented lines at the beginning of the file
  if (line(1:1).eq.'#' .or. line(1:1).eq.'!' .or. line(1:1).eq.'*') goto 1
  read(line,*) nlam
  allocate(lam(nlam))
  do i=1, nlam
     read (99, fmt=* ) lam(i)
  enddo
  close(99)
end subroutine read_lambda_grid

subroutine prepare_sparse()
  ! Set the flags for the wavelengths at which a scattering matrix
  ! should be written.
  use Defs
  implicit none
  integer i,il
  real (kind=dp) f
  ! Make sure the intervals span at least one grid step
  do i=1,nsparse
     ! Find the largest step in this region, the grid may be irregular
     f = 1d0
     do il=1,nlam-1
        if ((max(lam(il),lam(il+1)).ge.scatlammin(i)) .and. &
             (min(lam(il),lam(il+1)).le.scatlammax(i))) then
           f = max(f,lam(il+1)/lam(il),lam(il)/lam(il+1))
        endif
     enddo
     if (scatlammax(i)/scatlammin(i).lt.f) then
        scatlammin(i) = scatlammin(i)/sqrt(f)/1.0001
        scatlammax(i) = scatlammax(i)*sqrt(f)*1.0001
     endif
  enddo
  ! Set the flags
  do il=1,nlam
     do i=1,nsparse
        if ((lam(il).ge.scatlammin(i)) .and. (lam(il).le.scatlammax(i))) then
           iscatlam(il) = 1
           ! Make sure we can safely interpolate
           iscatlam(max(il-1,1)) = 1
           iscatlam(min(il+1,nlam)) = 1
           goto 1
        endif
     enddo
1    continue
  enddo
end subroutine prepare_sparse

!!! **** Routines to write output files

subroutine write_to_stdout(p,what,angle)
  ! ----------------------------------------------------------------------
  ! Just write the most important numbers to STDOUT
  ! The -print command line option takes a key that is interpreted here
  ! in order to select what information should be printed
  ! ----------------------------------------------------------------------
  use IOunits
  use Defs
  implicit none
  type(particle) :: p
  integer        :: i,iang
  character*(*)  :: what
  character*20   :: o
  real (kind=dp) :: angle,ang1,ang2
  do i=1,nlam
     select case(what)
     case('x') ! lam kabs ksca kext
        if ((i.eq.1).and.(.not.quiet)) then
           ! For human reading convenience, a header to STDOUT
           write(stde,'("     lam [um]      kabs          ksca          kext          gsca")')
           write(stde,'("----------------------------------------------------------------------")')
        endif
        write(stdo,'(1p,5e14.5)') lam(i),p%kabs(i),p%ksca(i),p%kext(i),p%g(i)
     case('a') ! kabs
        write(o,'(1p,e15.5)') p%kabs(i); write(stdo,'(A)') trim(adjustl(o))
     case('s') ! ksca
        write(o,'(1p,e15.5)') p%ksca(i); write(stdo,'(A)') trim(adjustl(o))
     case('e') ! kext
        write(o,'(1p,e15.5)') p%kext(i); write(stdo,'(A)') trim(adjustl(o))
     case('g') ! gsca
        write(o,'(1p,e15.5)') p%g(i)   ; write(stdo,'(A)') trim(adjustl(o))
     case('f','p') ! Scattering matrix elements
        if ((i.eq.1).and.(.not.quiet)) then
           if (what.eq.'f') then ! Full matrix
              write(stde,'("  ang[deg]    F11            F12            F22            F33            F34            F44 ")')
              write(stde,'("--------------------------------------------------------------------------------------------------")')
           else ! Just what is needed for linear polarization
              write(stde,'("  ang[deg]    F11            F12            |F12/F11|")')
              write(stde,'("-----------------------------------------------------")')
           endif
        endif
        ! For human reading convenience, a header to STDOUT?
        if ((nlam.gt.1).and.(.not.quiet)) write(stdo,'("lambda=",1p,4e15.5)') lam(i)
        ang1 = 0.d0
        do iang=1,nang
           ! In this loop, we select for which angles information should be printed.
           ! THis will normally be all angles.  If an angle has specified, we show the
           ! values for an angle at most 1 degree away from the requested angle.
           ! We could do a full interpolation, but for now we did not.
           ang2 = dble(iang-0.5)/dble(nang)*180.d0
           if ((angle.lt.0) .or. ((iang.eq.nang).or.((ang1.le.angle).and.(ang2.gt.angle)))) then
              if (what.eq.'f') then
                 write(stdo,'(f8.2,1p,6e15.5)') ang2,p%F(i)%F11(iang),p%F(i)%F12(iang), &
                      p%F(i)%F22(iang),p%F(i)%F33(iang),p%F(i)%F34(iang),p%F(i)%F44(iang)
              else if (what.eq.'p') then
                 write(stdo,'(f8.2,1p,3e15.5)') ang2,p%F(i)%F11(iang),p%F(i)%F12(iang), &
                      abs(p%F(i)%F12(iang)/p%F(i)%F11(iang))
              endif
              if (angle.ge.0) goto 1
           endif
           ang1 = ang2
        enddo
1       continue
     endselect
  enddo
end subroutine write_to_stdout

subroutine write_header (unit,cc,amin,amax,apow,amean,asig,na,lmin,lmax, &
     pcore,pmantle,rho_av,fmax,a0,struct,mfrac,nm)
  ! ----------------------------------------------------------------------
  ! Write a header describing the full setup of the calculation
  ! CC is the comment character that should be added in front of each line
  ! ----------------------------------------------------------------------
  use Defs
  implicit none
  integer        :: unit
  integer        :: na,i,nm
  real (kind=dp) :: amin,amax,apow,amean,asig,lmin,lmax,pcore,pmantle,rho_av
  real (kind=dp) :: fmax,a0,struct,mfrac(nm)
  real (kind=dp) :: ameans(3)
  character*(*)  :: cc
  character*20   :: sstruct

  call sdmeans(amin,amax,apow,amean,asig,ameans)
  write(unit,'(A,"============================================================================")') cc

  if (sdkind .eq. 'file') then
     write(unit,'(A," Opacities computed by OpTool        <a^n>=",1p,3e11.4e1)') cc,ameans_file
  else
     write(unit,'(A," Opacities computed by OpTool        <a^n>=",1p,3e11.4e1)') cc,ameans
  endif
  if (method .eq. 'MMF') then
     if (struct.gt.1.d0) then
        sstruct = '(fractal dimension)'
     else
        sstruct = '(filling factor)'
     endif
     write(unit,'(A," Method:   ",A3,"  a0=",f7.3,"  Struct=",f7.3,A20)') cc,method,a0,struct,trim(sstruct)
  else if (method .eq. 'CDE') then
     write(unit,'(A," Method:   ",A3)') cc,method
  else if (method .eq. 'SPH') then
     write(unit,'(A," Method:   ",A3,"  b/a=",f8.3)') cc,method,sph_ba
  else
     write(unit,'(A," Method:   ",A3,"  fmax=",f7.3)') cc,method,fmax
  endif
  write(unit,'(A," Parameters:")') cc
  if (sdkind.eq.'file') then
     ! size distribution comes from a file
     write(unit,'(A,"   amin [um]=",f11.3," amax [um]=",f11.3,"  na  =",I5,"    file=",A)') &
          cc,amin, amax, na, trim(sdfile)
  else if (sdkind.eq.'lgnm') then
     ! log-normal size distribution
     write(unit,'(A,"   amin [um]=",f11.3," amax [um]=",f11.3,"  na  =",I5,"    lgnm=",g0.4,":",g0.4)') &
          cc,amin, amax, na, amean, asig
  else if (sdkind.eq.'norm') then
     ! normal size distribution
     write(unit,'(A,"   amin [um]=",f11.3," amax [um]=",f11.3,"  na  =",I5,"    norm=",g0.4,":",g0.4)') &
          cc,amin, amax, na, amean, asig
  else
     ! power-law size distribution
     write(unit,'(A,"   amin [um]=",f11.3," amax [um]=",f11.3,"  na  =",I5,"     apow=",g10.2)') cc,amin, amax, na, apow
  endif
  write(unit,'(A,"   lmin [um]=",f11.3," lmax [um]=",f11.3,"  nlam=",I5,"     nang=",I6)') cc,lmin, lmax, nlam, nang
  write(unit,'(A,"   porosity =",f11.3," p_mantle =",f11.3,"  fmax=",g9.2," chop=  ",f4.1)') cc,pcore,pmantle,fmax,chopangle
  write(unit,'(A," Composition:")') cc
  write(unit,'(A,"  Where   mfrac  rho   Material")') cc
  write(unit,'(A,"  -----   -----  ----  -----------------------------------------------------")') cc
  do i=1,nm
     write(unit,'(A,"  ",A6,f7.3,f6.2,"  ",A)') cc,mat_loc(i), mfrac(i)/sum(mfrac(1:nm)),mat_rho(i),trim(mat_lnk(i))
  enddo
  if (rho_av .gt. 0.d0) then
     write(unit,'(A,"  - - -   - - -  -  -  - - - - - - - - - - - - - - - - - - - - - - - - - - -")') cc
     if ( (pcore+pmantle) .gt. 0.d0) then
        write(unit,'(A,"  ",A6,f7.3,f6.2,"  ","mixture of",i3," materials and vacuum")') cc,'grain  ', 1.0,rho_av,nm
     else
        write(unit,'(A,"  ",A6,f7.3,f6.2,"  ","mixture of",i3," materials")') cc,'grain  ', 1.0,rho_av,nm
     endif
  endif
  if (cc .ne. '') then
     write(unit,'(A,"----------------------------------------------------------------------------")') cc
     call write_command_line(unit,75,cc)
  endif
  write(unit,'(A,"============================================================================")') cc
end subroutine write_header

subroutine write_ascii_file(p,amin,amax,apow,amean,asig,na,lmin,lmax,fmax,a0,struct,pcore,pmantle,&
     mfrac,nm,label,scatter,for_radmc,progress)
  ! ----------------------------------------------------------------------
  ! Write an ASCII file with opacaties.
  ! The routine will include LABEL in the file name.  With the flag
  ! If the flag SCATTER is set, add the full scattering matrix.
  ! With the flag FOR_RADMC, the extension of the file becomes ".inp"
  ! and the normaliation of the scattering matrix is changed according
  ! to RADMC-3D's convention.
  ! ----------------------------------------------------------------------
  use Defs
  use IOunits
  implicit none
  real (kind=dp) :: amin,amax,apow,amean,asig,fmax,a0,struct,pcore,pmantle,mfrac(nm)
  real (kind=dp) :: lmin,lmax,f
  type(particle) :: p
  integer        :: na,i,ilam,iang,nm,i1,i2
  real (kind=dp) :: mu1,mu2,dmu,theta1,theta2,tot
  real (kind=dp),allocatable :: f11(:),f12(:),f22(:),f33(:),f34(:),f44(:)
  character*(*)  :: label
  character*(3)  :: ext
  character*(23) :: ml
  logical        :: scatter,for_radmc,progress
  character*500  :: file1,file2
  character*500  :: make_file_path ! Function

  if (for_radmc) then
     ext = 'inp'
     ml = 'Z11 Z12 Z22 Z33 Z34 Z44'
  else
     ext = 'dat'
     ml = 'F11 F12 F22 F33 F34 F44'
  endif

  if (label .eq. '') then
     file1 = "dustkappa"      // '.' // ext
     file2 = "dustkapscatmat" // '.' // ext
  else
     file1 = "dustkappa_"      // trim(label) // '.' // ext
     file2 = "dustkapscatmat_" // trim(label) // '.' // ext
  endif
  file1 = make_file_path(outdir,file1)
  file2 = make_file_path(outdir,file2)

  call remove_file_if_exists(file1)
  call remove_file_if_exists(file2)

  if (.not. scatter) then

     if (progress .and. .not. quiet) write(stde,'("Writing dust opacity output to file:  ",A)') trim(file1)
     open(20,file=file1,RECL=100000)
     call write_header(20,'#',amin,amax,apow,amean,asig,na,lmin,lmax, &
          pcore,pmantle,p%rho,fmax,a0,struct,mfrac,nm)
     if (for_radmc) then
        write(20,'("# Output file formatted for RADMC-3D, dustkappa, no scattering matrix")')
     else
        write(20,'("# Standard output file, no scattering matrix")')
     endif
     write(20,'("#    iformat")')
     write(20,'("#    nlambda")')
     write(20,'("#    lambda[um]  kabs [cm^2/g]  ksca [cm^2/g]    g_asymmetry")')
     write(20,'("#============================================================================")')
     write(20,*) 3  ! iformat
     write(20,*) nlam  ! number of lambda points
     do ilam=1,nlam
        write(20,'(1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6)') lam(ilam),p%Kabs(ilam),p%Ksca(ilam),p%g(ilam)
     enddo
     close(20)

  else

     if (progress) write(stde,'("Writing full scattering data to file: ",A)') trim(file2)
     open(20,file=file2,RECL=100000)
     call write_header(20,'#',amin,amax,apow,amean,asig,na,lmin,lmax, &
          pcore,pmantle,p%rho,fmax,a0,struct,mfrac,nm)
     if (for_radmc) then
        write(20,'("# Output file formatted for RADMC-3D, dustkapscatmat, RADMC normalization")')
     else
        write(20,'("# Standard output file, scattering matrix mormalization: <F11>=1/sr")')
     endif
     write(20,'("#    iformat                                     ! format number")')
     write(20,'("#    nlam                                        ! number of wavelengths")')
     write(20,'("#    nang                                        ! number of angles 0-180")')
     write(20,'("#")') 
     if (nsparse.eq.0) then
        write(20,'("#    lam(1)    kabs(1)    ksca(1)    g(1)        ! um, cm^2/g, cm^2/g, none")')
        write(20,'("#    ...")')
        write(20,'("#    lam(nlam) kabs(nlam) ksca(nlam) g(nlam)")')
     else
        write(20,'("#    lam(1) kabs(1) ksca(1) g(1) imat(1)         ! um, 2x cm^2/g, none, flg")')
        write(20,'("#    ...")')
        write(20,'("#    lam(nlam) kabs(nlam) ksca(nlam) g(nlam) imat(nlam)")')
     endif
     write(20,'("#")')
     write(20,'("#    ang(1)                                      ! ang(1)    must be 0")')
     write(20,'("#    ...")')
     write(20,'("#    ang(nang)                                   ! ang(nang) must be 180")')
     write(20,'("#")')
     write(20,'("#    ",A,                  "                     ! (ilam=   1,iang=   1)")') ml
     write(20,'("#    ...")')
     write(20,'("#    ",A,                  "                     ! (ilam=   1,iang=nang)")') ml
     write(20,'("#    ",A,                  "                     ! (ilam=   2,iang=   1)")') ml
     write(20,'("#    ... ...")')
     write(20,'("#    ",A,                  "                     ! (ilam=nlam,iang=nang)")') ml
     write(20,'("#============================================================================")')

     if (for_radmc) then
        if (nsparse.eq.0) then
           write(20,*) 1    ! iformat for RADMC-3D
        else
           write(20,*) 101  ! iformat for sparse RADMC-3D file
        endif
     else
        if (nsparse.eq.0) then
           write(20,*) 0    ! iformat standard file
        else
           write(20,*) 100  ! iformat for sparse stnadard file
        endif
     endif

     write(20,*) nlam   ! Number of wavelength points
     if (for_radmc) then
        write(20,*) nang+1 ! Number of angular points
     else
        write(20,*) nang
     endif
     write(20,*)         ! an empty line
     ! The opacities as function of lambda
     do ilam=1,nlam
        if (nsparse.eq.0) then
           write(20,'(1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6)') lam(ilam),p%Kabs(ilam),p%Ksca(ilam),p%g(ilam)
        else
           write(20,'(1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6,i5)') lam(ilam),p%Kabs(ilam),p%Ksca(ilam),p%g(ilam),iscatlam(ilam)
        endif
     enddo

     write(20,*)      ! an empty line
     ! The angular grid
     if (for_radmc) then
        do iang=0,nang
           write(20,'(f11.5)') dble(iang)/dble(nang)*180.d0
        enddo
     else
        do iang=1,nang
           write(20,'(f11.5)') dble(iang-0.5)/dble(nang)*180.d0
        enddo
     endif
        
     write(20,*)      ! an empty line
     ! Write the scattering matrix.
     if (for_radmc) then
        allocate(f11(0:nang),f12(0:nang),f22(0:nang))
        allocate(f33(0:nang),f34(0:nang),f44(0:nang))
     endif
     do ilam=1,nlam
        if ((nsparse.eq.0) .or. (iscatlam(ilam).eq.1)) then
           if (for_radmc) then
              ! We need the values at the cell boundaries, this requires
              ! interpolation and extrapolation, and then renormalization.
              ! First, interpolate and extrapolate.  For the extrapolation,
              ! we assume  the same value that we had for the cell center.
              do iang=0,nang
                 i1 = max(1,iang); i2=min(iang+1,nang)
                 f11(iang) = 0.5d0 * ( p%F(ilam)%F11(i1) + p%F(ilam)%F11(i2) )
                 f12(iang) = 0.5d0 * ( p%F(ilam)%F12(i1) + p%F(ilam)%F12(i2) )
                 f22(iang) = 0.5d0 * ( p%F(ilam)%F22(i1) + p%F(ilam)%F22(i2) )
                 f33(iang) = 0.5d0 * ( p%F(ilam)%F33(i1) + p%F(ilam)%F33(i2) )
                 f34(iang) = 0.5d0 * ( p%F(ilam)%F34(i1) + p%F(ilam)%F34(i2) )
                 f44(iang) = 0.5d0 * ( p%F(ilam)%F44(i1) + p%F(ilam)%F44(i2) )
              enddo
              ! Do the integration of f11
              tot = 0.d0
              do iang=1,nang
                 theta1 = dble(iang-1)/dble(nang) * pi; theta2 = dble(iang)/dble(nang) * pi
                 mu1 = cos(theta1); mu2 = cos(theta2); dmu = mu1-mu2
                 tot = tot + 0.5d0 * (f11(iang-1)+f11(iang)) * dmu
              enddo
              tot = 2.d0 * pi * tot
              ! Comppute the scaling factor
              f = p%ksca(ilam)/tot
              ! Apply the scaling factor while writing the numbers
              do iang=0,nang
                 write(20,'(1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6)') &
                      f * f11(iang), f * f12(iang), f * f22(iang), &
                      f * f33(iang), f * f34(iang), f * f44(iang)
              enddo
           else
              do i=1,nang
                 write(20,'(1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6,1p,e15.6)') &
                      p%F(ilam)%F11(i),p%F(ilam)%F12(i),p%F(ilam)%F22(i), &
                      p%F(ilam)%F33(i),p%F(ilam)%F34(i),p%F(ilam)%F44(i)
              enddo
           endif
        endif
     enddo ! end do ilam=1,nlam
     if (for_radmc) deallocate(f11,f12,f22,f33,f34,f44)
     close(20)
  endif   ! end if (not scatter)
end subroutine write_ascii_file

subroutine sdmeans(a1,a2,p,mn,sig,ameans)
  ! Compute the moments of the size disribution
  ! The results are returned in AMEANS, an array of three: <a>, <a^2>**(1/2), <a^3>**(1/3)
  ! a1      minimum grain radius
  ! a2      maximum grain radius
  ! p       powerlaw for grain size distribution f(a) ~ a^(-p)
  ! mn      mean size for (log-)normal size distribution f(a) ~ (1/a) exp( ((log a/a0)/sig)**2 )
  ! sig     sigma for (log-)normal size distribution
  ! If both mn and sig are nonzero, we use the log-normal size distribution
  ! for sig>0, and the normal one for sig<0.  If not, we use the powerlaw.
  implicit none
  integer, parameter     :: dp = selected_real_kind(P=15)
  integer, parameter     :: ns = 1000
  real (kind=dp) :: a1,a2,p,mn,sig,ameans(3)
  real (kind=dp) :: r,nr,tot(3),totn
  real (kind=dp) :: aminlog,amaxlog,expo,pow
  integer :: is

  aminlog = log10(a1)
  amaxlog = log10(a2)
  pow = -p
  if (abs((a2-a1)/a1) .lt. 1d-6) then
     ameans(1) = a1; ameans(2) = a1; ameans(3) = a1
  else 
     tot(1) = 0.d0; tot(2) = 0.d0; tot(3) = 0.d0; totn=0.d0
     do is=1,ns
        r=10d0**(aminlog + (amaxlog-aminlog)*real(is-1)/real(ns-1))
        if (abs(mn*sig) .gt. 0.d0) then
           ! normal or log-normal size distribution
           if (sig.lt.0d0) then  ! normal
              expo = 0.5*((r-mn)/sig)**2
           else                  ! log-normal
              expo = 0.5*(alog(r/mn)/sig)**2
           endif
           if (expo > 99d0) then
              nr = 0.d0
           else
              nr = exp(-1.0*expo)
           endif
        else
           ! powerlaw size distribution
           nr = r**(pow+1d0)
        endif
        totn = totn+nr
        tot(1) = tot(1) + nr*r
        tot(2) = tot(2) + nr*r**2
        tot(3) = tot(3) + nr*r**3
     enddo
     if (totn .eq. 0.d0) totn = 1.d0
     ameans(1) = tot(1)/totn
     ameans(2) = sqrt(tot(2)/totn)
     ameans(3) = (tot(3)/totn)**(1.d0/3.d0)
  endif
end subroutine sdmeans

subroutine stoperror
  ! Stop the program.
  ! We call this routine if the program was not able to do what it was
  ! supposed to do.
  ! Normally this means that the program simply will stop with exit code 0.
  ! This is the most comfortable for interactive use from the command line,
  ! because the program will have written to SDTERR what went wrong, and
  ! the user will be spared looking at a backtrace.
  ! However, if optool was called with the -err switch, the program will
  ! exit with error code 1. This is best when optool is called from within
  ! another program, because this will signal to the caller that the
  ! expected output will not be present.
  
  use Defs
  if (stoperr) then
     error stop 1
  else
     stop
  endif
end subroutine stoperror

!!! **** File Variables

! Local Variables:
! eval: (outline-minor-mode)
! outline-regexp: "!!!\\|\\(program\\|subroutine\\|function\\|module\\)\\>"
! outline-heading-alist: (("!!!" . 1) ("program" . 2) ("subroutine" . 2) ("module" . 2) ("function" . 2))
! End:
