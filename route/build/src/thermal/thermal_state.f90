MODULE thermal_state
! ==============================================================================
! Self-contained configuration, forcing buffers, lake NetCDF catalog, and
! distributed per-reach/per-lake thermal state for mizuRoute.
! ==============================================================================

  USE nrtype,          ONLY: i4b, dp, lgt, strLen
  USE public_var,      ONLY: charMissing, realMissing, integerMissing
  USE eccc_lake_hydro, ONLY: lake_hydro_params, lake_hydro_state

  implicit none

  save

  ! --------------------------------------------------------------------------
  ! User control options (configurable via control file / TOML)
  ! --------------------------------------------------------------------------
  logical(lgt),          public :: is_thermal_sim        = .false.      ! master switch for stream & lake temperature
  real(dp),              public :: dt_hydro              = 60.0_dp      ! lake hydrodynamic substep [s]
  real(dp),              public :: dz_lake               = 1.0_dp       ! lake vertical grid spacing [m]
  real(dp),              public :: z_tquv                = 20.0_dp      ! atmospheric forcing reference height [m]

  ! Separate lake bathymetry / initial profile / parameters NetCDF file
  character(len=strLen), public :: fname_lake_therm      = charMissing
  character(len=strLen), public :: dname_lake_therm      = 'lake'
  character(len=strLen), public :: dname_lev_therm       = 'lev'
  character(len=strLen), public :: vname_lake_id         = 'lake_id'
  character(len=strLen), public :: vname_lake_lat        = 'lake_lat'
  character(len=strLen), public :: vname_lake_z          = 'lake_z'
  character(len=strLen), public :: vname_lake_area       = 'lake_area'
  character(len=strLen), public :: vname_lake_temp       = 'lake_temp_init'
  character(len=strLen), public :: vname_lake_ice        = 'lake_init_ice'
  character(len=strLen), public :: vname_lake_snow       = 'lake_init_snow'
  character(len=strLen), public :: vname_lake_nlev       = 'lake_n_bathy'

  ! Meteorological forcing variable names in forcing NetCDF (fname_qsim)
  character(len=strLen), public :: vname_sw_rad          = charMissing  ! incoming shortwave radiation [W/m2]
  character(len=strLen), public :: vname_lw_rad          = charMissing  ! incoming longwave radiation [W/m2]
  character(len=strLen), public :: vname_air_temp        = charMissing  ! air temperature [K]
  character(len=strLen), public :: vname_sp_hum          = charMissing  ! specific humidity [kg/kg]
  character(len=strLen), public :: vname_pressure        = charMissing  ! surface pressure [Pa]
  character(len=strLen), public :: vname_wind            = charMissing  ! wind speed [m/s]
  character(len=strLen), public :: vname_lat_temp        = charMissing  ! optional lateral runoff temperature [degC or K]

  ! Thermal restart & output controls
  character(len=strLen), public :: fname_therm_state_in  = charMissing  ! optional explicit thermal restart file
  logical(lgt),          public :: out_therm_water_temp  = .true.       ! output stream/lake outflow waterTemp [degC]
  logical(lgt),          public :: out_therm_stream_flux = .true.       ! output surface heat flux components [W/m2]
  logical(lgt),          public :: out_therm_lake_sfc    = .true.       ! output lake surface temp & WSE
  logical(lgt),          public :: out_therm_lake_ice    = .true.       ! output lake ice thickness & snow depth
  logical(lgt),          public :: out_therm_lake_flux   = .true.       ! output lake evap, SH, LH, SWnet, LWnet
  logical(lgt),          public :: out_therm_lake_prof   = .true.       ! output 2D (seg, lev) lake temp profiles [degC]

  ! --------------------------------------------------------------------------
  ! Lake NetCDF catalog (read on masterproc, broadcast to all MPI tasks)
  ! --------------------------------------------------------------------------
  integer(i4b),          public :: nLakes_nc        = 0
  integer(i4b),          public :: max_lev_nc       = 0
  integer(i4b),          public :: max_water_layers = 0
  integer(i4b), allocatable, public :: lake_nc_id(:)
  real(dp),     allocatable, public :: lake_nc_lat(:)
  real(dp),     allocatable, public :: lake_nc_z(:,:)       ! (max_lev_nc, nLakes_nc)
  real(dp),     allocatable, public :: lake_nc_area(:,:)    ! (max_lev_nc, nLakes_nc)
  real(dp),     allocatable, public :: lake_nc_temp(:,:)    ! (max_lev_nc, nLakes_nc)
  real(dp),     allocatable, public :: lake_nc_ice(:)       ! (nLakes_nc)
  real(dp),     allocatable, public :: lake_nc_snow(:)      ! (nLakes_nc)
  integer(i4b), allocatable, public :: lake_nc_nlev(:)      ! (nLakes_nc)

  ! --------------------------------------------------------------------------
  ! HRU forcing arrays (global on masterproc; mainstem & trib per rank)
  ! --------------------------------------------------------------------------
  real(dp), allocatable, public :: hru_swrad(:)
  real(dp), allocatable, public :: hru_lwrad(:)
  real(dp), allocatable, public :: hru_airtemp(:)
  real(dp), allocatable, public :: hru_sphum(:)
  real(dp), allocatable, public :: hru_pres(:)
  real(dp), allocatable, public :: hru_wind(:)
  real(dp), allocatable, public :: hru_lat_temp(:)

  real(dp), allocatable, public :: hru_swrad_main(:),   hru_swrad_trib(:)
  real(dp), allocatable, public :: hru_lwrad_main(:),   hru_lwrad_trib(:)
  real(dp), allocatable, public :: hru_airtemp_main(:), hru_airtemp_trib(:)
  real(dp), allocatable, public :: hru_sphum_main(:),   hru_sphum_trib(:)
  real(dp), allocatable, public :: hru_pres_main(:),    hru_pres_trib(:)
  real(dp), allocatable, public :: hru_wind_main(:),    hru_wind_trib(:)
  real(dp), allocatable, public :: hru_lat_temp_main(:),hru_lat_temp_trib(:)

  ! --------------------------------------------------------------------------
  ! Per-reach / per-lake thermal state container
  ! --------------------------------------------------------------------------
  type, public :: therm_rch_type
    integer(i4b)          :: reach_id    = integerMissing
    logical(lgt)          :: is_lake     = .false.
    logical(lgt)          :: lake_active = .false.
    integer(i4b)          :: lake_nc_idx = integerMissing

    ! Current timestep reach-averaged meteorological forcing
    real(dp)              :: sw_rad      = 0.0_dp
    real(dp)              :: lw_rad      = 0.0_dp
    real(dp)              :: air_temp    = 273.15_dp
    real(dp)              :: sp_hum      = 0.0_dp
    real(dp)              :: pressure    = 101325.0_dp
    real(dp)              :: wind        = 0.1_dp
    real(dp)              :: lat_temp    = realMissing

    ! Stream / reach thermal routing states (indexed by routing method 1..nRoutes)
    real(dp), allocatable :: heat_mass(:,:)   ! (0:1, nRoutes) [degC * m3]
    real(dp), allocatable :: heat_flux(:)     ! (nRoutes)      [degC * m3/s]
    real(dp), allocatable :: water_temp(:)    ! (nRoutes)      [degC]

    ! Stream surface energy balance diagnostics [W/m2]
    real(dp)              :: stream_qnet  = 0.0_dp
    real(dp)              :: stream_swnet = 0.0_dp
    real(dp)              :: stream_lwnet = 0.0_dp
    real(dp)              :: stream_sh    = 0.0_dp
    real(dp)              :: stream_lh    = 0.0_dp

    ! Lake hydrodynamic state and pre/post-routing surface buffers
    type(lake_hydro_params) :: lpar
    type(lake_hydro_state)  :: lst
    real(dp), allocatable   :: Q_sol_water_buf(:)
    real(dp)                :: F_surf_buf = 0.0_dp
    real(dp)                :: tau_x_buf  = 0.0_dp
    real(dp)                :: tau_y_buf  = 0.0_dp
  end type therm_rch_type

  type(therm_rch_type), allocatable, public :: thermRch(:)

CONTAINS

  ! --------------------------------------------------------------------------
  ! Return index in thermRch(:) corresponding to (is_main, segIndex)
  ! --------------------------------------------------------------------------
  pure function thermal_slot(is_main, segIndex) result(iSlot)
    USE globalData, ONLY: masterproc, nRch_mainstem, nTribOutlet

    logical(lgt), intent(in) :: is_main
    integer(i4b), intent(in) :: segIndex
    integer(i4b)             :: iSlot

    if (masterproc .and. (.not. is_main)) then
      iSlot = nRch_mainstem + nTribOutlet + segIndex
    else
      iSlot = segIndex
    end if
  end function thermal_slot

END MODULE thermal_state
