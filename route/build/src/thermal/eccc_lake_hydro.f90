MODULE eccc_lake_hydro
! ==============================================================================
! 1D Lake Temperature, Ice/Snow, and Hydrodynamics Core
! Extracted and refactored from ECCC_Lakecarbon (2026-11-25) for thread-safe
! multi-lake execution within mizuRoute (OpenMP + MPI safe; zero mutable globals).
! ==============================================================================

  USE nrtype, ONLY: i4b, dp, lgt

  implicit none

  private
  public :: lake_hydro_params
  public :: lake_hydro_state
  public :: init_lake_from_profile
  public :: step_lake_surface
  public :: step_lake_column
  public :: T_f

  ! --- Physical Constants ---
  real(dp), parameter :: g        = 9.81_dp                ! Gravitational acceleration [m/s2]
  real(dp), parameter :: sigma    = 5.67e-8_dp             ! Stefan-Boltzmann constant [W/m2/K4]
  real(dp), parameter :: epsilon  = 0.99_dp                ! Longwave emissivity of water/ice surface [-]
  real(dp), parameter :: rho_ref  = 1000.0_dp              ! Reference freshwater density [kg/m3]
  real(dp), parameter :: rho_i    = 913.0_dp               ! Ice density [kg/m3]
  real(dp), parameter :: rho_w    = 1000.0_dp              ! Pure water density [kg/m3]
  real(dp), parameter :: C_pi     = 2062.0_dp              ! Specific heat capacity of ice [J/kg/K]
  real(dp), parameter :: C_pw     = 4186.0_dp              ! Specific heat capacity of water [J/kg/K]
  real(dp), parameter :: L_fi     = 3.34e5_dp * 913.0_dp   ! Latent heat of fusion for ice per volume [J/m3]
  real(dp), parameter :: L_fs     = 3.34e5_dp              ! Latent heat of fusion for snow [J/kg]
  real(dp), parameter :: T_f      = 273.15_dp              ! Freezing point of water [K]
  real(dp), parameter :: T_m      = 273.15_dp              ! Melting temperature threshold [K]
  real(dp), parameter :: PI       = 3.14159265359_dp
  real(dp), parameter :: Rd       = 287.058_dp             ! Specific gas constant for dry air [J/kg/K]
  real(dp), parameter :: Rv       = 461.495_dp             ! Specific gas constant for water vapour [J/kg/K]
  real(dp), parameter :: RdRv     = Rd / Rv                ! Molar mass ratio water vapour / dry air [-]
  real(dp), parameter :: Cp_air   = 1005.0_dp              ! Specific heat capacity of air [J/kg/K]
  real(dp), parameter :: vk       = 0.4_dp                 ! von Karman constant [-]

  ! --- Model Calibration Parameters ---
  real(dp), parameter :: Mix_Length_Scale = 0.41_dp        ! Mixing length scale factor [-]
  real(dp), parameter :: Kt_molecular     = 1.4e-7_dp      ! Background molecular thermal diffusivity [m2/s]
  real(dp), parameter :: Cd_bed           = 0.0025_dp      ! Lakebed drag coefficient [-]
  real(dp), parameter :: Cd_ice           = 0.0035_dp      ! Ice bottom drag coefficient [-]
  real(dp), parameter :: h_we             = 40.0_dp        ! Water-to-ice convective heat transfer coeff [W/m2/K]
  real(dp), parameter :: alpha_ow         = 0.06_dp        ! Open water albedo [-]
  real(dp), parameter :: alpha_mi         = 0.55_dp        ! Melting ice albedo [-]
  real(dp), parameter :: rho_snow_fresh   = 250.0_dp       ! Initial fresh snow density [kg/m3]
  real(dp), parameter :: rho_snow_max     = 450.0_dp       ! Maximum compacted snow density [kg/m3]
  real(dp), parameter :: C1_yen           = 1.39e-3_dp     ! Yen compaction rate coeff [1/m/s]
  real(dp), parameter :: C2_yen           = 0.021_dp       ! Yen empirical compaction factor [m3/kg]
  real(dp), parameter :: charn            = 0.0175_dp      ! Charnock coefficient [-]
  real(dp), parameter :: z0m_ice          = 5.0e-4_dp      ! Roughness length for ice/snow [m]

  ! --- Spectral Shortwave Attenuation Parameters (3 Bands: NIR, VIS, UV) ---
  integer(i4b), parameter :: N_BANDS = 3
  real(dp), parameter :: f_band(N_BANDS)      = [0.45_dp, 0.45_dp, 0.10_dp]
  real(dp), parameter :: kappa_snow(N_BANDS)  = [20.0_dp, 3.0_dp,  6.0_dp]
  real(dp), parameter :: kappa_ice(N_BANDS)   = [10.0_dp, 1.2_dp,  2.5_dp]
  real(dp), parameter :: kappa_water(N_BANDS) = [12.0_dp, 0.25_dp, 0.6_dp]

  integer(i4b), parameter :: DEFAULT_N_ICE  = 5
  integer(i4b), parameter :: DEFAULT_N_SNOW = 5
  integer(i4b), parameter :: DEFAULT_N_SED  = 5

  ! --- Per-lake static geometry & parameters ---
  type, public :: lake_hydro_params
    integer(i4b)          :: n_water = 0
    integer(i4b)          :: n_ice   = DEFAULT_N_ICE
    integer(i4b)          :: n_snow  = DEFAULT_N_SNOW
    integer(i4b)          :: n_sed   = DEFAULT_N_SED
    real(dp)              :: dz_water = 1.0_dp
    real(dp)              :: D_max    = 0.0_dp
    real(dp)              :: V_total_init = 0.0_dp
    real(dp)              :: lat_deg  = 50.0_dp
    real(dp)              :: zrefm    = 20.0_dp
    real(dp)              :: zrefh    = 20.0_dp
    real(dp), allocatable :: z_nodes(:)       ! (n_water)
    real(dp), allocatable :: z_interfaces(:)  ! (n_water + 1)
    real(dp), allocatable :: A_int(:)         ! (n_water + 1) [m2]
    real(dp), allocatable :: V_layer(:)       ! (n_water) [m3]
    real(dp), allocatable :: A_contact(:)     ! (n_water) [m2]
    real(dp), allocatable :: L_scale(:)       ! (n_water + 1) [m]
  end type lake_hydro_params

  ! --- Per-lake prognostic & diagnostic state ---
  type, public :: lake_hydro_state
    logical(lgt)          :: initialized   = .false.
    logical(lgt)          :: is_ice_covered = .false.
    real(dp)              :: h_ice         = 0.0_dp
    real(dp)              :: h_snow        = 0.0_dp
    real(dp)              :: SWE_snow      = 0.0_dp
    real(dp)              :: rho_snow      = rho_snow_fresh
    real(dp)              :: MeltEnergy    = 0.0_dp
    real(dp)              :: WSE           = 0.0_dp
    real(dp)              :: T_sfc         = T_f + 4.0_dp
    real(dp)              :: evap_rate_ms  = 0.0_dp  ! positive upward [m/s]
    real(dp)              :: F_sens        = 0.0_dp  ! positive downward [W/m2]
    real(dp)              :: F_lat         = 0.0_dp  ! positive downward [W/m2]
    real(dp)              :: F_sw_net      = 0.0_dp  ! net shortwave absorbed [W/m2]
    real(dp)              :: F_lw_net      = 0.0_dp  ! net longwave [W/m2]
    real(dp)              :: Q_sed_flux    = 0.0_dp  ! [W/m2]
    real(dp), allocatable :: T_water(:)      ! (n_water) [K]
    real(dp), allocatable :: U_curr(:)       ! (n_water) [m/s]
    real(dp), allocatable :: V_curr(:)       ! (n_water) [m/s]
    real(dp), allocatable :: q_turb(:)       ! (n_water + 1) [m/s]
    real(dp), allocatable :: T_sed(:,:)      ! (n_sed, n_water) [K]
    real(dp), allocatable :: grid_z_ice(:)   ! (n_ice + 1) [m]
    real(dp), allocatable :: T_ice(:)        ! (n_ice) [K]
    real(dp), allocatable :: grid_z_snow(:)  ! (n_snow + 1) [m]
    real(dp), allocatable :: T_snow(:)       ! (n_snow) [K]
  end type lake_hydro_state

CONTAINS

  ! --------------------------------------------------------------------------
  ! Initialize a lake's vertical grid, geometry, and initial state from a
  ! hypsometric curve (raw_z, raw_area) and initial temperature profile (raw_T).
  ! --------------------------------------------------------------------------
  subroutine init_lake_from_profile(raw_z, raw_area, raw_T, n_pts, dz_in, lat_in, &
                                    zrefm_in, zrefh_in, init_ice, init_snow, &
                                    params, st, ierr, message)
    integer(i4b),            intent(in)    :: n_pts
    real(dp),                intent(in)    :: raw_z(n_pts), raw_area(n_pts), raw_T(n_pts)
    real(dp),                intent(in)    :: dz_in, lat_in, zrefm_in, zrefh_in
    real(dp),                intent(in)    :: init_ice, init_snow
    type(lake_hydro_params), intent(out)   :: params
    type(lake_hydro_state),  intent(out)   :: st
    integer(i4b),            intent(out)   :: ierr
    character(*),            intent(out)   :: message

    integer(i4b) :: i, N
    real(dp)     :: d_max, dz_use
    real(dp), allocatable :: raw_T_C(:)

    ierr = 0
    message = 'init_lake_from_profile/'

    if (n_pts < 2) then
      ierr = 20
      message = trim(message) // 'hypsometric profile needs at least 2 points'
      return
    end if

    d_max = maxval(raw_z(1:n_pts))
    if (d_max <= 0.0_dp) then
      ierr = 20
      message = trim(message) // 'maximum lake depth must be > 0'
      return
    end if

    ! Ensure at least 2 water layers for 1D vertical diffusion/turbulence stencil
    dz_use = dz_in
    N = nint(d_max / dz_use)
    if (N < 2) then
      N = 2
      dz_use = d_max / real(N, dp)
    end if

    params%n_water  = N
    params%n_ice    = DEFAULT_N_ICE
    params%n_snow   = DEFAULT_N_SNOW
    params%n_sed    = DEFAULT_N_SED
    params%dz_water = dz_use
    params%D_max    = d_max
    params%lat_deg  = lat_in
    params%zrefm    = zrefm_in
    params%zrefh    = zrefh_in

    allocate(params%z_nodes(N), params%z_interfaces(N+1), params%A_int(N+1), &
             params%V_layer(N), params%A_contact(N), params%L_scale(N+1), stat=ierr)
    if (ierr /= 0) then
      message = trim(message) // 'allocation failure for lake_hydro_params'
      return
    end if

    do i = 1, N
      params%z_nodes(i) = (real(i, dp) - 0.5_dp) * dz_use
    end do
    do i = 1, N + 1
      params%z_interfaces(i) = real(i - 1, dp) * dz_use
    end do

    call linear_interp(raw_z(1:n_pts), raw_area(1:n_pts), n_pts, params%z_interfaces, N + 1, params%A_int)

    ! Auto-detect Celsius vs Kelvin in input profile
    allocate(raw_T_C(n_pts))
    if (maxval(raw_T(1:n_pts)) > 200.0_dp) then
      raw_T_C = raw_T(1:n_pts) - T_f
    else
      raw_T_C = raw_T(1:n_pts)
    end if

    ! Guard cross-sectional areas and layer volumes from zero division
    params%A_int(1) = max(params%A_int(1), 1.0_dp)
    do i = 2, N
      params%A_int(i) = max(params%A_int(i), 1.0_dp)
    end do
    params%A_int(N+1) = max(params%A_int(N+1), 0.0_dp)

    do i = 1, N
      params%V_layer(i)   = max(dz_use * 0.5_dp * (params%A_int(i) + params%A_int(i+1)), 1.0_dp)
      params%A_contact(i) = abs(params%A_int(i) - params%A_int(i+1))
    end do
    params%V_total_init = sum(params%V_layer)

    call calc_mixing_length_prof(params%z_interfaces, params%A_int, params%L_scale)

    ! Allocate state arrays
    allocate(st%T_water(N), st%U_curr(N), st%V_curr(N), st%q_turb(N+1), &
             st%T_sed(params%n_sed, N), &
             st%grid_z_ice(params%n_ice + 1), st%T_ice(params%n_ice), &
             st%grid_z_snow(params%n_snow + 1), st%T_snow(params%n_snow), stat=ierr)
    if (ierr /= 0) then
      message = trim(message) // 'allocation failure for lake_hydro_state'
      return
    end if

    call linear_interp(raw_z(1:n_pts), raw_T_C, n_pts, params%z_nodes, N, st%T_water)
    st%T_water = max(st%T_water + T_f, T_f)

    st%U_curr = 0.0_dp
    st%V_curr = 0.0_dp
    st%q_turb = 1.0e-5_dp
    do i = 1, N
      st%T_sed(:, i) = st%T_water(i)
    end do

    st%WSE        = 0.0_dp
    st%h_ice      = max(init_ice, 0.0_dp)
    st%h_snow     = max(init_snow, 0.0_dp)
    st%rho_snow   = rho_snow_fresh
    st%SWE_snow   = st%h_snow * (st%rho_snow / rho_w)
    st%MeltEnergy = 0.0_dp
    st%grid_z_ice = 0.0_dp
    st%T_ice      = T_f
    st%grid_z_snow = 0.0_dp
    st%T_snow     = T_f

    if (st%h_ice > 1.0e-3_dp) then
      st%is_ice_covered = .true.
      call linspace(0.0_dp, st%h_ice, params%n_ice + 1, st%grid_z_ice)
      call linspace(T_f - 1.0_dp, T_f, params%n_ice, st%T_ice)
      if (st%h_snow > 0.0_dp) then
        call linspace(0.0_dp, st%h_snow, params%n_snow + 1, st%grid_z_snow)
        call linspace(T_f - 2.0_dp, T_f - 1.0_dp, params%n_snow, st%T_snow)
      end if
      st%T_sfc = st%T_water(1)
    else
      st%h_ice          = 0.0_dp
      st%h_snow         = 0.0_dp
      st%SWE_snow       = 0.0_dp
      st%is_ice_covered = .false.
      st%T_sfc          = st%T_water(1)
    end if

    st%evap_rate_ms = 0.0_dp
    st%F_sens       = 0.0_dp
    st%F_lat        = 0.0_dp
    st%F_sw_net     = 0.0_dp
    st%F_lw_net     = 0.0_dp
    st%Q_sed_flux   = 0.0_dp
    st%initialized  = .true.

    deallocate(raw_T_C)
  end subroutine init_lake_from_profile

  ! --------------------------------------------------------------------------
  ! Step 1 (pre-routing): Surface energy balance, solar attenuation, ice/snow
  ! thermodynamics, and evaporation rate [m/s] for mizuRoute lake water balance.
  ! --------------------------------------------------------------------------
  subroutine step_lake_surface(params, st, dt, Ta_K, F_sw, F_lw, qa, P_hPa, U_wind_in, &
                               precip_ms, F_surf_heat_total, Q_sol_water, tau_x, tau_y)
    type(lake_hydro_params), intent(in)    :: params
    type(lake_hydro_state),  intent(inout) :: st
    real(dp),                intent(in)    :: dt                 ! outer time step [s]
    real(dp),                intent(in)    :: Ta_K               ! air temp [K]
    real(dp),                intent(in)    :: F_sw               ! incoming SW [W/m2]
    real(dp),                intent(in)    :: F_lw               ! incoming LW [W/m2]
    real(dp),                intent(in)    :: qa                 ! specific humidity [kg/kg]
    real(dp),                intent(in)    :: P_hPa              ! surface pressure [hPa]
    real(dp),                intent(in)    :: U_wind_in          ! wind speed [m/s]
    real(dp),                intent(in)    :: precip_ms          ! precipitation rate [m/s]
    real(dp),                intent(out)   :: F_surf_heat_total  ! [W/m2]
    real(dp),                intent(out)   :: Q_sol_water(:)     ! (n_water) [W/m3]
    real(dp),                intent(out)   :: tau_x, tau_y       ! wind stress [N/m2]

    real(dp) :: U_wind, Precip_m, snow_rate, Ta_C
    real(dp) :: T_s, z0m, F_sens, F_lat, alb_used
    real(dp) :: grad_T, F_cond_bot, F_water_to_ice, dh_ice, dsi
    real(dp) :: d_rho_yen, d_melt_swe
    real(dp) :: Q_sol_snow(params%n_snow), Q_sol_ice(params%n_ice)
    real(dp) :: snowmelt(params%n_snow), icemelt(params%n_ice)

    U_wind    = max(abs(U_wind_in), 0.1_dp)
    Precip_m  = max(precip_ms, 0.0_dp) * dt
    Ta_C      = Ta_K - T_f
    snow_rate = 0.0_dp
    if (Ta_C < 0.0_dp) snow_rate = Precip_m

    ! Check ice formation if open water surface cools below freezing
    if (st%T_water(1) < T_f .and. .not. st%is_ice_covered) then
      st%h_ice = C_pw * rho_w * sum(params%V_layer * max(T_f - st%T_water, 0.0_dp)) / (L_fi * params%A_int(1))
      if (st%h_ice > 1.0e-3_dp) then
        st%is_ice_covered = .true.
        st%T_water        = max(st%T_water, T_f)
        st%SWE_snow       = 0.0_dp
        st%h_snow         = 0.0_dp
        st%rho_snow       = rho_snow_fresh
        st%MeltEnergy     = 0.0_dp
        call linspace(0.0_dp, st%h_ice, params%n_ice + 1, st%grid_z_ice)
        call linspace(T_f, T_f, params%n_ice, st%T_ice)
      else
        st%h_ice = 0.0_dp
      end if
    end if

    call solar_radiation(F_sw, st%h_snow, st%h_ice, st%MeltEnergy, &
                         st%grid_z_snow, st%grid_z_ice, params%z_interfaces, &
                         params%A_int, params%V_layer, &
                         Q_sol_snow, Q_sol_ice, Q_sol_water, alb_used)
    st%F_sw_net = F_sw * (1.0_dp - alb_used)

    if (.not. st%is_ice_covered) then
      T_s = st%T_water(1)
      call calc_turb_fluxes(.false., Ta_K, T_s, U_wind, qa, P_hPa, params%zrefm, params%zrefh, &
                            z0m, tau_x, F_sens, F_lat)
      tau_y = 0.0_dp
      st%F_sens   = F_sens
      st%F_lat    = F_lat
      st%F_lw_net = epsilon * (F_lw - sigma * (T_s**4))
      F_surf_heat_total = st%F_lw_net + F_sens + F_lat - snow_rate * rho_w * L_fs / dt
      ! F_lat is positive downward; evaporation is positive upward [m/s]
      st%evap_rate_ms = -F_lat / (2.5e6_dp * rho_w)
      st%T_sfc        = T_s
    else
      tau_x = 0.0_dp
      tau_y = 0.0_dp

      call solve_snow_ice_diffusion(st%T_snow, st%T_ice, st%grid_z_snow, st%grid_z_ice, &
                                    Q_sol_snow, Q_sol_ice, st%h_snow, st%rho_snow, dt, &
                                    Ta_K, U_wind, qa, P_hPa, params%zrefm, params%zrefh, &
                                    F_lw, st%MeltEnergy, snowmelt, icemelt, &
                                    st%F_sens, st%F_lat, st%F_lw_net, st%T_sfc)
      d_melt_swe = st%MeltEnergy * dt / (L_fs * rho_w) + sum(snowmelt) * (st%rho_snow / rho_w)

      grad_T = (T_m - st%T_ice(params%n_ice)) / (0.5_dp * (st%grid_z_ice(params%n_ice+1) - st%grid_z_ice(params%n_ice)))
      F_cond_bot     = 2.034_dp * grad_T
      F_water_to_ice = h_we * (st%T_water(1) - T_f)
      dh_ice = st%h_ice - F_water_to_ice * dt / L_fi
      dh_ice = 0.5_dp * (dh_ice + sqrt(max(dh_ice**2 + 4.0_dp * F_cond_bot * st%h_ice * dt / L_fi, 0.0_dp))) - st%h_ice
      dh_ice = dh_ice - sum(icemelt)
      F_surf_heat_total = -F_water_to_ice

      ! Suppress liquid open-water evaporation under ice cover
      st%evap_rate_ms = 0.0_dp

      if (snow_rate > 0.0_dp .and. st%SWE_snow <= 0.0_dp) then
        call linspace(Ta_K, Ta_K, params%n_snow, st%T_snow)
      end if

      if (st%SWE_snow + snow_rate > 0.0_dp) then
        d_rho_yen = st%rho_snow * C1_yen * st%SWE_snow * exp(-C2_yen * st%rho_snow) * dt
        st%rho_snow = d_rho_yen + (st%SWE_snow + snow_rate) / &
                      (st%SWE_snow / st%rho_snow + snow_rate / rho_snow_fresh)
        if (st%rho_snow > rho_snow_max) st%rho_snow = rho_snow_max
      end if

      st%SWE_snow = st%SWE_snow + snow_rate - d_melt_swe
      if (st%SWE_snow < 0.0_dp) then
        d_melt_swe  = -st%SWE_snow
        dh_ice      = dh_ice - d_melt_swe * (rho_w / rho_i)
        st%SWE_snow = 0.0_dp
      end if

      st%h_ice = max(st%h_ice + dh_ice, 0.0_dp)

      ! Snow-ice formation from negative freeboard flooding
      dsi = st%h_ice * (rho_i / rho_w - 1.0_dp) + st%SWE_snow
      if (dsi > 0.0_dp) then
        st%SWE_snow = max(st%SWE_snow - dsi, 0.0_dp)
        st%h_ice    = st%h_ice + dsi * (rho_w / rho_i)
      end if

      st%h_snow = st%SWE_snow * (rho_w / st%rho_snow)
      if (st%h_snow > 0.0_dp) then
        call linspace(0.0_dp, st%h_snow, params%n_snow + 1, st%grid_z_snow)
      else
        st%h_snow      = 0.0_dp
        st%grid_z_snow = 0.0_dp
      end if

      if (st%h_ice <= 1.0e-3_dp) then
        st%is_ice_covered = .false.
        st%h_ice          = 0.0_dp
        st%h_snow         = 0.0_dp
        st%SWE_snow       = 0.0_dp
        st%MeltEnergy     = 0.0_dp
        st%grid_z_ice     = 0.0_dp
        st%grid_z_snow    = 0.0_dp
      else
        call linspace(0.0_dp, st%h_ice, params%n_ice + 1, st%grid_z_ice)
      end if
    end if

  end subroutine step_lake_surface

  ! --------------------------------------------------------------------------
  ! Step 2 (post-routing): Sub-stepped 1D water column hydrodynamics,
  ! turbulence closure (MY2.2), sediment heat, and density-matched inflow.
  ! --------------------------------------------------------------------------
  subroutine step_lake_column(params, st, dt, dt_hydro, Q_in_m3s, T_in_K, &
                              reach_vol_m3, F_surf_heat_total, Q_sol_water, tau_x, tau_y)
    type(lake_hydro_params), intent(in)    :: params
    type(lake_hydro_state),  intent(inout) :: st
    real(dp),                intent(in)    :: dt
    real(dp),                intent(in)    :: dt_hydro
    real(dp),                intent(in)    :: Q_in_m3s
    real(dp),                intent(in)    :: T_in_K
    real(dp),                intent(in)    :: reach_vol_m3
    real(dp),                intent(in)    :: F_surf_heat_total
    real(dp),                intent(in)    :: Q_sol_water(:)
    real(dp),                intent(in)    :: tau_x, tau_y

    integer(i4b) :: n_sub, sub_step
    real(dp)     :: dt_sub, Q_sed_flux

    n_sub  = max(1_i4b, nint(dt / max(dt_hydro, 1.0_dp)))
    dt_sub = dt / real(n_sub, dp)

    do sub_step = 1, n_sub
      call step_sediment_heat(st%T_sed, st%T_water, dt_sub, Q_sed_flux)
      call step_inflow_outflow(st%T_water, Q_in_m3s, T_in_K, params%V_layer, dt_sub)
      call step_hydrodynamics(st%T_water, st%U_curr, st%V_curr, st%q_turb, params%L_scale, &
                              F_surf_heat_total, Q_sol_water, Q_sed_flux, tau_x, tau_y, &
                              dt_sub, params%dz_water, params%A_int, params%V_layer, &
                              params%A_contact, params%lat_deg)
    end do

    st%Q_sed_flux = Q_sed_flux
    st%WSE        = (reach_vol_m3 - params%V_total_init) / params%A_int(1)
    if (.not. st%is_ice_covered) then
      st%T_sfc = st%T_water(1)
    end if
  end subroutine step_lake_column

  ! ==========================================================================
  ! Internal physical & numerical routines (pure / thread-safe)
  ! ==========================================================================

  subroutine linear_interp(x, y, n, xi, ni, yi)
    integer(i4b), intent(in)  :: n, ni
    real(dp),     intent(in)  :: x(n), y(n), xi(ni)
    real(dp),     intent(out) :: yi(ni)
    integer(i4b) :: i, j
    real(dp)     :: slope, dx
    do i = 1, ni
      if (xi(i) <= x(1)) then
        yi(i) = y(1)
      else if (xi(i) >= x(n)) then
        yi(i) = y(n)
      else
        yi(i) = y(n)
        do j = 1, n - 1
          if (xi(i) >= x(j) .and. xi(i) <= x(j+1)) then
            dx = x(j+1) - x(j)
            if (abs(dx) > 1.0e-12_dp) then
              slope = (y(j+1) - y(j)) / dx
              yi(i) = y(j) + slope * (xi(i) - x(j))
            else
              yi(i) = 0.5_dp * (y(j) + y(j+1))
            end if
            exit
          end if
        end do
      end if
    end do
  end subroutine linear_interp

  subroutine solve_tdma(a, b, c, d, x, n)
    integer(i4b), intent(in)  :: n
    real(dp),     intent(in)  :: a(n), b(n), c(n), d(n)
    real(dp),     intent(out) :: x(n)
    real(dp)     :: cp(n), dp_arr(n), m
    integer(i4b) :: i

    if (n <= 0) return
    if (n == 1) then
      x(1) = d(1) / b(1)
      return
    end if

    m         = b(1)
    cp(1)     = c(1) / m
    dp_arr(1) = d(1) / m
    do i = 2, n
      m = b(i) - a(i) * cp(i-1)
      if (i < n) cp(i) = c(i) / m
      dp_arr(i) = (d(i) - a(i) * dp_arr(i-1)) / m
    end do
    x(n) = dp_arr(n)
    do i = n - 1, 1, -1
      x(i) = dp_arr(i) - cp(i) * x(i+1)
    end do
  end subroutine solve_tdma

  function get_density(T_K) result(rho)
    real(dp), intent(in) :: T_K
    real(dp) :: T, rho
    T   = T_K - 273.15_dp
    rho = (-9.09529e-3_dp * T**2) + (6.793952e-2_dp * T) + &
          (1.001685e-4_dp * T**3) - (1.120083e-6_dp * T**4) + &
          (6.536332e-9_dp * T**5) + 999.842594_dp
  end function get_density

  function get_density_prof(T_prof) result(rho)
    real(dp), intent(in) :: T_prof(:)
    real(dp) :: rho(size(T_prof))
    integer(i4b) :: i
    do i = 1, size(T_prof)
      rho(i) = get_density(T_prof(i))
    end do
  end function get_density_prof

  function esat_liq(T) result(esat)
    real(dp), intent(in) :: T
    real(dp) :: esat
    esat = 6.11_dp * exp(17.67_dp * (T - 273.15_dp) / max(T - 29.65_dp, 1.0_dp))
  end function esat_liq

  function esat_ice(T) result(esat)
    real(dp), intent(in) :: T
    real(dp) :: esat
    esat = 6.11_dp * exp(21.875_dp * (T - 273.15_dp) / max(T - 7.65_dp, 1.0_dp))
  end function esat_ice

  function e_to_q(e, P) result(q)
    real(dp), intent(in) :: e, P
    real(dp) :: q
    q = RdRv * e / max(P - (1.0_dp - RdRv) * e, 1.0_dp)
  end function e_to_q

  function q_to_e(q, P) result(e)
    real(dp), intent(in) :: q, P
    real(dp) :: e
    e = q * P / (RdRv + (1.0_dp - RdRv) * q)
  end function q_to_e

  subroutine linspace(x1, x2, n, res)
    real(dp),     intent(in)  :: x1, x2
    integer(i4b), intent(in)  :: n
    real(dp),     intent(out) :: res(n)
    integer(i4b) :: i
    real(dp)     :: dx
    if (n <= 0) return
    if (n == 1) then
      res(1) = x2
      return
    end if
    dx = (x2 - x1) / real(n - 1, dp)
    do i = 1, n
      res(i) = x1 + real(i - 1, dp) * dx
    end do
  end subroutine linspace

  subroutine step_sediment_heat(T_sed, T_w, dt, Q_flux)
    real(dp), intent(inout) :: T_sed(:,:)
    real(dp), intent(in)    :: T_w(:), dt
    real(dp), intent(out)   :: Q_flux
    real(dp), parameter :: K_sed  = 2.2_dp
    real(dp), parameter :: dz_sed = 1.5_dp
    real(dp), parameter :: C_psed = 2.0e6_dp
    integer(i4b) :: k, n

    n = size(T_w)
    Q_flux = K_sed * (T_sed(1, n) - T_w(n)) / dz_sed
    do k = 1, n
      T_sed(1, k) = T_sed(1, k) - (K_sed * (T_sed(1, k) - T_w(k)) / dz_sed) * dt / C_psed
    end do
  end subroutine step_sediment_heat

  subroutine solar_radiation(F_sw_day, h_snow, h_ice, melt, &
                             grid_z_snow, grid_z_ice, grid_z_water, &
                             A_int, V_l, Q_sol_snow, Q_sol_ice, Q_sol_water, alb)
    real(dp), intent(in)  :: F_sw_day, h_snow, h_ice, melt
    real(dp), intent(in)  :: grid_z_snow(:), grid_z_ice(:), grid_z_water(:)
    real(dp), intent(in)  :: A_int(:), V_l(:)
    real(dp), intent(out) :: Q_sol_snow(:), Q_sol_ice(:), Q_sol_water(:)
    real(dp), intent(out) :: alb

    integer(i4b) :: b, k
    real(dp)     :: I_band_top(N_BANDS), I_band_bot(N_BANDS)
    real(dp)     :: dz_layer, dI_band, F_sw_net

    Q_sol_snow  = 0.0_dp
    Q_sol_ice   = 0.0_dp
    Q_sol_water = 0.0_dp

    if (h_ice <= 1.0e-5_dp) then
      alb = alpha_ow
    else if (h_snow > 0.0_dp) then
      if (melt > 0.0_dp) then
        alb = 0.65_dp
      else
        alb = 0.75_dp
      end if
    else
      alb = min(alpha_mi, 0.44_dp * h_ice**0.28_dp + 0.08_dp)
    end if

    F_sw_net = F_sw_day * (1.0_dp - alb)
    if (F_sw_net <= 0.0_dp) return

    do b = 1, N_BANDS
      I_band_top(b) = F_sw_net * f_band(b)
    end do

    if (h_snow > 0.0_dp) then
      do k = 1, size(Q_sol_snow)
        dz_layer = grid_z_snow(k+1) - grid_z_snow(k)
        if (dz_layer <= 0.0_dp) cycle
        do b = 1, N_BANDS
          if (I_band_top(b) <= 0.0_dp) cycle
          I_band_bot(b) = I_band_top(b) * exp(-kappa_snow(b) * dz_layer)
          dI_band       = I_band_top(b) - I_band_bot(b)
          Q_sol_snow(k) = Q_sol_snow(k) + (dI_band / dz_layer)
          I_band_top(b) = I_band_bot(b)
        end do
      end do
    end if

    if (h_ice > 0.0_dp) then
      do k = 1, size(Q_sol_ice)
        dz_layer = grid_z_ice(k+1) - grid_z_ice(k)
        if (dz_layer <= 0.0_dp) cycle
        do b = 1, N_BANDS
          if (I_band_top(b) <= 0.0_dp) cycle
          I_band_bot(b) = I_band_top(b) * exp(-kappa_ice(b) * dz_layer)
          dI_band       = I_band_top(b) - I_band_bot(b)
          Q_sol_ice(k)  = Q_sol_ice(k) + (dI_band / dz_layer)
          I_band_top(b) = I_band_bot(b)
        end do
      end do
    end if

    do k = 1, size(Q_sol_water)
      dz_layer = grid_z_water(k+1) - grid_z_water(k)
      if (dz_layer <= 0.0_dp) cycle
      do b = 1, N_BANDS
        if (I_band_top(b) <= 0.0_dp) cycle
        I_band_bot(b)  = I_band_top(b) * exp(-kappa_water(b) * dz_layer)
        dI_band        = I_band_top(b) * A_int(k) - I_band_bot(b) * A_int(k+1)
        Q_sol_water(k) = Q_sol_water(k) + (dI_band / V_l(k))
        I_band_top(b)  = I_band_bot(b)
      end do
    end do
  end subroutine solar_radiation

  subroutine step_inflow_outflow(T, Q, Ti, V, dt)
    real(dp), intent(inout) :: T(:)
    real(dp), intent(in)    :: Q, Ti, dt, V(:)
    real(dp)     :: rho_in, rho_lake, min_diff, Q_eff
    integer(i4b) :: k, k_ins, n

    if (Q < 1.0e-8_dp) return
    n        = size(T)
    rho_in   = get_density(Ti)
    k_ins    = 1
    min_diff = 1.0e6_dp

    do k = 1, n
      rho_lake = get_density(T(k))
      if (abs(rho_lake - rho_in) < min_diff) then
        min_diff = abs(rho_lake - rho_in)
        k_ins    = k
      end if
    end do

    Q_eff    = min(Q * dt, V(k_ins))
    T(k_ins) = (T(k_ins) * (V(k_ins) - Q_eff) + Ti * Q_eff) / V(k_ins)
    if (k_ins > 1) then
      do k = 1, k_ins - 1
        Q_eff = min(Q * dt, V(k))
        T(k)  = (T(k) * (V(k) - Q_eff) + T(k+1) * Q_eff) / V(k)
      end do
    end if
  end subroutine step_inflow_outflow

  subroutine calc_mixing_length_prof(zi, Ai, L)
    real(dp), intent(in)  :: zi(:), Ai(:)
    real(dp), intent(out) :: L(:)
    real(dp)     :: zm
    integer(i4b) :: n, i, j

    n = size(zi) - 1
    L = 0.0_dp
    do i = 2, n
      do j = i, n
        zm   = 0.5_dp * (zi(j) + zi(j+1))
        L(i) = L(i) + zi(i) * (zm - zi(i)) * (Ai(j) - Ai(j+1)) / max(zm, 1.0e-12_dp)
      end do
      if (Ai(i) > 0.0_dp) then
        L(i) = Mix_Length_Scale * L(i) / Ai(i)
      else
        L(i) = 0.0_dp
      end if
    end do
  end subroutine calc_mixing_length_prof

  function rho_air(T, q, P) result(rho)
    real(dp), intent(in) :: T, q, P
    real(dp) :: rho, e
    e   = q_to_e(q, P)
    rho = 100.0_dp * (P - e) / (Rd * T) + 100.0_dp * e / (Rv * T)
  end function rho_air

  function mu_air(T) result(mu)
    real(dp), intent(in) :: T
    real(dp) :: mu
    mu = 1.716e-5_dp * (384.15_dp / (T + 111.0_dp)) * (T / 273.15_dp)**1.5_dp
  end function mu_air

  function stab_psi(zL, heat) result(psi)
    real(dp),     intent(in) :: zL
    logical(lgt), intent(in) :: heat
    real(dp) :: x, psi
    if (zL < 0.0_dp) then
      x = (1.0_dp - (16.0_dp * zL))**0.25_dp
      if (heat) then
        psi = 2.0_dp * log((1.0_dp + x * x) / 2.0_dp)
      else
        psi = 2.0_dp * log((1.0_dp + x) / 2.0_dp) + log((1.0_dp + x * x) / 2.0_dp) - 2.0_dp * atan(x) + PI / 2.0_dp
      end if
    else if (zL >= 0.0_dp .and. zL < 0.5_dp) then
      psi = -5.0_dp * zL
    else if (zL >= 0.5_dp .and. zL < 10.0_dp) then
      psi = (0.5_dp / (zL * zL)) - (4.25_dp / zL) - 7.0_dp * log(zL) - 0.852_dp
    else
      psi = -7.0_dp * log(10.0_dp) - 1.272_dp
    end if
  end function stab_psi

  subroutine calc_turb_fluxes(ice, Ta, Ts, UV, qa, P, zrefm, zrefh, z0m, tau, SH, LH)
    logical(lgt), intent(in)  :: ice
    real(dp),     intent(in)  :: Ta, Ts, UV, qa, P, zrefm, zrefh
    real(dp),     intent(out) :: z0m, tau, SH, LH

    real(dp)     :: rho_a, visc_a, Tvirt, qs, Lv, psim, psih, z0h
    real(dp)     :: u_star, t_star, q_star, u_old, Tv_flux, invMOL
    real(dp)     :: denom_m, denom_h
    integer(i4b) :: iter
    integer(i4b), parameter :: max_iter = 50

    rho_a  = rho_air(Ta, qa, P)
    visc_a = mu_air(Ta) / rho_a
    Tvirt  = Ta * (1.0_dp + 0.61_dp * qa)

    if (ice) then
      qs = e_to_q(esat_ice(Ts), P)
      Lv = 2.834e6_dp
    else
      qs = e_to_q(esat_liq(Ts), P)
      Lv = 2.5e6_dp
    end if

    psim   = 0.0_dp
    psih   = 0.0_dp
    u_star = max(0.04_dp * UV, 1.0e-4_dp)

    do iter = 1, max_iter
      u_old = u_star
      if (ice) then
        z0m = max(z0m_ice, 0.11_dp * visc_a / u_star)
      else
        z0m = charn * u_star * u_star / g + 0.11_dp * visc_a / u_star
      end if
      z0m = min(z0m, 0.2_dp * zrefm)
      z0h = max(sqrt(z0m * vk * visc_a / u_star), 1.0e-9_dp)

      denom_m = max(log(zrefm / z0m) - psim, 0.1_dp)
      denom_h = max(log(zrefh / z0h) - psih, 0.1_dp)

      u_star = max(vk * UV / denom_m, 1.0e-4_dp)
      t_star = vk * (Ta - Ts) / denom_h
      q_star = vk * (qa - qs) / denom_h

      if (iter > 1 .and. abs(u_star - u_old) < u_old * 1.0e-4_dp) exit

      Tv_flux = u_star * t_star + 0.61_dp * Ta * u_star * q_star
      invMOL  = vk * g * Tv_flux / (Tvirt * u_star**3)
      psim    = stab_psi(zrefm * invMOL, .false.)
      psih    = stab_psi(zrefh * invMOL, .true.)
    end do

    tau = rho_a * u_star * u_star
    SH  = rho_a * Cp_air * u_star * t_star
    LH  = rho_a * Lv * u_star * q_star
  end subroutine calc_turb_fluxes

  subroutine solve_snow_ice_diffusion(Ts, Ti, zs, zi, Qs, Qi, hs, rs, dt, Ta, U, qa, P, &
                                      zrefm, zrefh, F_lw, MeltEnergy, snowmelt, icemelt, &
                                      F_sens_out, F_lat_out, F_lw_net_out, T_sfc_out)
    real(dp), intent(inout) :: Ts(:), Ti(:)
    real(dp), intent(in)    :: zs(:), zi(:), Qs(:), Qi(:), hs, rs, dt, Ta, U, qa, P, zrefm, zrefh, F_lw
    real(dp), intent(out)   :: snowmelt(:), icemelt(:), MeltEnergy
    real(dp), intent(out)   :: F_sens_out, F_lat_out, F_lw_net_out, T_sfc_out

    real(dp), allocatable :: a(:), b(:), c(:), rhs(:), x(:), Tex(:)
    integer(i4b) :: N_snow, n_nodes, i, r
    real(dp)     :: dzu, dzd, dza, t_diff, z0m, tau
    real(dp)     :: Rsi, dze_s, dze_i, k_ice, k_snow, Cp_ice, Cp_snow
    real(dp)     :: Tstar, F_sens, F_lat, SHp5, LHp5, SHm5, LHm5, F_net_star, F_net_dT, eff_transfer

    if (hs > 0.0_dp) then
      N_snow = size(Ts)
    else
      N_snow = 0
    end if
    n_nodes = N_snow + size(Ti) + 1
    allocate(a(n_nodes), b(n_nodes), c(n_nodes), rhs(n_nodes), x(n_nodes), Tex(n_nodes))
    a = 0.0_dp; b = 0.0_dp; c = 0.0_dp; rhs = 0.0_dp
    snowmelt = 0.0_dp; icemelt = 0.0_dp; MeltEnergy = 0.0_dp

    k_ice   = 2.034_dp
    k_snow  = 2.22362_dp * (rs / 1000.0_dp)**1.885_dp
    Cp_ice  = rho_i * C_pi
    Cp_snow = rs * C_pi

    if (N_snow > 0) then
      Tstar        = Ts(1)
      eff_transfer = k_snow / (0.5_dp * zs(2))
    else
      Tstar        = Ti(1)
      eff_transfer = k_ice / (0.5_dp * zi(2))
    end if

    call calc_turb_fluxes(.true., Ta, Tstar,          U, qa, P, zrefm, zrefh, z0m, tau, F_sens, F_lat)
    call calc_turb_fluxes(.true., Ta, Tstar + 0.5_dp, U, qa, P, zrefm, zrefh, z0m, tau, SHp5,   LHp5)
    call calc_turb_fluxes(.true., Ta, Tstar - 0.5_dp, U, qa, P, zrefm, zrefh, z0m, tau, SHm5,   LHm5)

    F_sens_out   = F_sens
    F_lat_out    = F_lat
    F_lw_net_out = epsilon * (F_lw - sigma * (Tstar**4))
    F_net_star   = F_lw_net_out + F_sens + F_lat
    F_net_dT     = 4.0_dp * epsilon * sigma * (Tstar**3) + (SHm5 - SHp5) + (LHm5 - LHp5)
    b(1)   = F_net_dT + eff_transfer
    c(1)   = -eff_transfer
    rhs(1) = F_net_star + F_net_dT * Tstar

    if (N_snow > 0) then
      Rsi   = 0.5_dp * (zs(N_snow+1) - zs(N_snow)) / k_snow + 0.5_dp * zi(2) / k_ice
      dze_s = Rsi * k_snow
      dze_i = Rsi * k_ice

      do i = 1, N_snow
        r = i + 1
        if (i == 1) then
          dzu = 0.5_dp * zs(2)
        else
          dzu = 0.5_dp * (zs(i+1) - zs(i-1))
        end if
        if (i == N_snow) then
          dzd = dze_s
        else
          dzd = 0.5_dp * (zs(i+2) - zs(i))
        end if

        dza    = zs(i+1) - zs(i)
        t_diff = (k_snow / Cp_snow) * dt / dza

        b(r)   = 1.0_dp + t_diff / dzu + t_diff / dzd
        a(r)   = -t_diff / dzu
        c(r)   = -t_diff / dzd
        rhs(r) = Ts(i) + (Qs(i) * dt) / Cp_snow
      end do
    end if

    do i = 1, size(Ti)
      r   = i + N_snow + 1
      dzu = 0.5_dp * zi(2)
      if (N_snow > 0) dzu = dze_i
      if (i > 1) dzu = 0.5_dp * (zi(i+1) - zi(i-1))
      if (r == n_nodes) then
        dzd = 0.5_dp * (zi(i+1) - zi(i))
      else
        dzd = 0.5_dp * (zi(i+2) - zi(i))
      end if

      dza    = zi(i+1) - zi(i)
      t_diff = (k_ice / Cp_ice) * dt / dza

      b(r)   = 1.0_dp + t_diff / dzu + t_diff / dzd
      a(r)   = -t_diff / dzu
      c(r)   = -t_diff / dzd
      rhs(r) = Ti(i) + (Qi(i) * dt) / Cp_ice
    end do

    r = n_nodes
    Tex    = rhs - T_m
    rhs(r) = rhs(r) - c(r) * T_m
    c(r)   = 0.0_dp
    call solve_tdma(a, b, c, rhs, x, n_nodes)

    if (maxval(x) > T_m) then
      MeltEnergy = F_net_star + (Tstar - T_m) * F_net_dT
      if (MeltEnergy >= 0.0_dp) then
        x = T_m
      else
        do i = 1, n_nodes - 2
          r      = n_nodes - i
          rhs(r) = rhs(r) - c(r) * T_m
          c(r)   = 0.0_dp
          x      = T_m
          call solve_tdma(a(1:r), b(1:r), c(1:r), rhs(1:r), x(1:r), r)
          if (maxval(x) == T_m) exit
          if (r == 2) then
            x = T_m
            if (N_snow > 0) then
              Tex(2) = Tex(2) + (MeltEnergy * dt) / (zs(2) * Cp_snow)
            else
              Tex(2) = Tex(2) + (MeltEnergy * dt) / (zi(2) * Cp_ice)
            end if
          end if
        end do
        MeltEnergy = 0.0_dp
      end if
    end if

    if (r < n_nodes) Tex(r+1) = Tex(r+1) + a(r+1) * (T_m - x(r))
    if (N_snow > 0) then
      Ts       = x(2:(N_snow+1))
      snowmelt = C_pi / L_fs * Tex(2:(N_snow+1)) * (zs(2:(N_snow+1)) - zs(1:N_snow))
      where (Ts < T_m) snowmelt = 0.0_dp
    end if
    Ti      = x((N_snow+2):n_nodes)
    icemelt = C_pi / L_fs * Tex((N_snow+2):n_nodes) * (zi(2:(size(Ti)+1)) - zi(1:size(Ti)))
    where (Ti < T_m) icemelt = 0.0_dp

    T_sfc_out = x(1)
    deallocate(a, b, c, rhs, x, Tex)
  end subroutine solve_snow_ice_diffusion

  subroutine step_hydrodynamics(T, U, V, q, L, F_surf, Qw, Q_sed, tx, ty, dt, dz, A_int, V_l, A_cont, lat_deg)
    real(dp), intent(inout) :: T(:), U(:), V(:), q(:)
    real(dp), intent(in)    :: L(:), F_surf, Qw(:), Q_sed, tx, ty, dt, dz
    real(dp), intent(in)    :: A_int(:), V_l(:), A_cont(:), lat_deg
    real(dp) :: Km(size(T)), Kh(size(T))

    call turbulence_my22(U, V, T, q, L, dt, dz, tx, ty, Km, Kh, V_l)
    call solve_momentum(U, V, Km, tx, ty, dt, dz, A_int, V_l, lat_deg)
    call solve_heat_diffusion(T, Kh, F_surf, Qw, Q_sed, dt, dz, A_int, V_l, A_cont)
  end subroutine step_hydrodynamics

  subroutine turbulence_my22(U, V, T, q, L, dt, dz, tx, ty, Km, Kh, V_l)
    real(dp), intent(in)    :: U(:), V(:), T(:), dt, dz, tx, ty, L(:), V_l(:)
    real(dp), intent(inout) :: q(:)
    real(dp), intent(out)   :: Km(:), Kh(:)

    real(dp) :: tau, u_star, Hs, ustar2_sfc, ustar2_bed, T_int, K_background, Tp, kw, Ust0, dUstdz
    real(dp) :: V_w, A_upper, A_lower, S_bed, D_upper, D_lower, B_source, B_sink, d_m
    real(dp) :: Rho(size(U)), S2(size(U)), N2(size(U)), Ri(size(U)), Kk_cell(size(U))
    real(dp) :: Kk(size(U)+1), eps_int(size(U)+1), k_int(size(U)+1)
    real(dp) :: a(size(U)+1), b(size(U)+1), c(size(U)+1), rhs(size(U)+1)
    real(dp) :: d_rho, d_U, d_V, q_int, l_geo, l_int, l_galp, Ri_use, b1, rf, root_term, Sm, Sh
    real(dp), parameter :: k_min = 1.0e-10_dp
    integer(i4b) :: n, i

    n = size(U)
    Km = 0.0_dp; Kh = 0.0_dp; S2 = 0.0_dp; N2 = 0.0_dp; Ri = 0.0_dp
    Kk = 0.0_dp; eps_int = 0.0_dp; k_int = 0.0_dp
    a  = 0.0_dp; b = 0.0_dp; c = 0.0_dp; rhs = 0.0_dp

    tau    = sqrt(tx**2 + ty**2)
    u_star = sqrt(tau / rho_ref)
    Tp     = max(185.0_dp * sqrt(tau / 1.225_dp) / g, 0.1_dp)
    kw     = 4.0_dp * PI * PI / (g * Tp * Tp)
    Hs     = 15.0_dp * tau
    Ust0   = 2.0_dp * (2.0_dp * PI / Tp) * kw * (0.5_dp * Hs)**2

    Rho = get_density_prof(T)

    do i = 1, n - 1
      d_rho  = Rho(i+1) - Rho(i)
      d_U    = U(i+1) - U(i)
      d_V    = V(i+1) - V(i)
      S2(i)  = (d_U**2 + d_V**2) / (dz**2) + 1.0e-20_dp
      N2(i)  = (g / rho_ref) * d_rho / dz
      Ri(i)  = N2(i) / S2(i)

      q_int  = q(i+1)
      l_geo  = L(i+1)
      l_int  = l_geo
      if (N2(i) > 1.0e-8_dp) then
        l_galp = 0.53_dp * q_int / sqrt(N2(i))
        l_int  = min(l_geo, l_galp)
      end if

      Ri_use    = min(Ri(i), 0.33_dp)
      b1        = 0.245_dp + 1.1_dp * Ri_use
      root_term = max(b1**2 - 0.98_dp * Ri_use, 0.0_dp)
      rf        = min(0.5_dp * (b1 - sqrt(root_term)), 0.191_dp)

      Sm = 0.392_dp * (1.0_dp - rf / 0.191_dp) * (1.0_dp - rf / 0.245_dp) / &
           ((1.0_dp - rf) * (1.0_dp - rf / 0.223_dp))
      Sh = 0.392_dp * (1.0_dp - rf / 0.191_dp) / (1.0_dp - rf)

      T_int        = 0.5_dp * (T(i) + T(i+1)) - 273.15_dp
      K_background = 1.0e-6_dp * (1.79_dp - 0.051_dp * T_int + 5.9e-4_dp * T_int**2)
      Km(i)        = Sm * q_int * l_int + K_background
      Kh(i)        = Sh * q_int * l_int + Kt_molecular
      Kk(i+1)      = Kh(i)
      eps_int(i+1) = q(i+1)**3 / max(16.6_dp * l_int, 1.0e-6_dp)
      k_int(i+1)   = max(0.5_dp * q(i+1)**2, k_min)
    end do

    k_int(1) = 36742.0_dp * u_star**3.3333_dp
    Kk(1)    = 0.392_dp * sqrt(2.0_dp * k_int(1)) * 6.0_dp * tau
    do i = 1, n
      Kk_cell(i) = 0.5_dp * (Kk(i) + Kk(i+1))
    end do

    b(1) = 1.0_dp
    if (tau < 1.0e-10_dp) then
      ustar2_sfc = Cd_ice * (U(1)**2 + V(1)**2)
    else
      ustar2_sfc = k_int(1) * 0.3_dp
    end if
    rhs(1) = max(ustar2_sfc / 0.3_dp, k_min)

    do i = 2, n
      V_w     = 0.5_dp * (V_l(i-1) + V_l(i))
      A_upper = V_l(i-1) / dz
      A_lower = V_l(i)   / dz

      S_bed = Cd_bed * sqrt(U(i-1)**2 + V(i-1)**2)**3 * (A_upper - A_lower) / (2.0_dp * V_w) + &
              Cd_bed * sqrt(U(i)  **2 + V(i)  **2)**3 * (A_upper - A_lower) / (2.0_dp * V_w)

      dUstdz  = Ust0 * exp(-2.0_dp * kw * real(i - 1, dp) * dz) * 2.0_dp * kw
      D_upper = (A_upper * Kk_cell(i-1)) / dz
      D_lower = (A_lower * Kk_cell(i))   / dz

      if (N2(i-1) < 0.0_dp) then
        B_source = -Kh(i-1) * N2(i-1)
        B_sink   = 0.0_dp
      else
        B_source = 0.0_dp
        B_sink   = Kh(i-1) * N2(i-1)
      end if

      d_m  = (eps_int(i) + B_sink) / k_int(i)
      a(i) = -(dt / V_w) * D_upper
      c(i) = -(dt / V_w) * D_lower
      b(i) = 1.0_dp + (dt / V_w) * (D_upper + D_lower) + dt * d_m

      rhs(i) = k_int(i) + dt * (Km(i-1) * S2(i-1) + Km(i-1) * (sqrt(S2(i-1)) + dUstdz) * dUstdz + B_source + S_bed)
    end do

    b(n+1)     = 1.0_dp
    ustar2_bed = Cd_bed * (U(n)**2 + V(n)**2)
    rhs(n+1)   = max(ustar2_bed / 0.3_dp, k_min)

    call solve_tdma(a, b, c, rhs, k_int, n + 1)
    q = sqrt(2.0_dp * max(k_int, k_min))
  end subroutine turbulence_my22

  subroutine solve_momentum(U, V, Km, tx, ty, dt, dz, A_int, V_l, lat_deg)
    real(dp), intent(inout) :: U(:), V(:)
    real(dp), intent(in)    :: Km(:), tx, ty, dt, dz, A_int(:), V_l(:), lat_deg

    integer(i4b) :: n, i
    real(dp) :: a(size(U)), b(size(U)), c(size(U)), rhs_u(size(U)), rhs_v(size(U))
    real(dp) :: U_star(size(U)), V_star(size(U)), U_pg(size(U)), V_pg(size(U))
    real(dp) :: term, tu, td, f0, Gx, Gy, pg_denom_u, pg_denom_v

    n  = size(U)
    f0 = 2.0_dp * 7.292e-5_dp * sin(lat_deg * PI / 180.0_dp)
    a = 0.0_dp; b = 0.0_dp; c = 0.0_dp
    rhs_u = U; rhs_v = V

    if (n == 1) then
      b(1) = 1.0_dp
      rhs_u(1) = rhs_u(1) + (tx * A_int(1) * dt) / (rho_ref * V_l(1))
      rhs_v(1) = rhs_v(1) + (ty * A_int(1) * dt) / (rho_ref * V_l(1))
    else
      do i = 1, n
        if (i == 1) then
          term     = (Km(1) * A_int(2) * dt) / (V_l(i) * dz)
          b(i)     = 1.0_dp + term
          c(i)     = -term
          rhs_u(i) = rhs_u(i) + (tx * A_int(1) * dt) / (rho_ref * V_l(i))
          rhs_v(i) = rhs_v(i) + (ty * A_int(1) * dt) / (rho_ref * V_l(i))
        else if (i == n) then
          term = (Km(n-1) * A_int(n) * dt) / (V_l(i) * dz)
          b(i) = 1.0_dp + term
          a(i) = -term
        else
          tu   = (Km(i-1) * A_int(i)   * dt) / (V_l(i) * dz)
          td   = (Km(i)   * A_int(i+1) * dt) / (V_l(i) * dz)
          b(i) = 1.0_dp + tu + td
          a(i) = -tu
          c(i) = -td
        end if
      end do
    end if

    b = b + (Cd_bed * sqrt(U**2 + V**2) * (A_int(1:n) - A_int(2:(n+1))) * dt) / V_l
    if (tx**2 + ty**2 < 1.0e-20_dp) then
      b(1) = b(1) + (Cd_ice * sqrt(U(1)**2 + V(1)**2) * A_int(1) * dt) / V_l(1)
    end if

    call solve_tdma(a, b, c, rhs_u, U_star, n)
    call solve_tdma(a, b, c, rhs_v, V_star, n)

    rhs_u(:) = dt; rhs_v(:) = dt
    call solve_tdma(a, b, c, rhs_u, U_pg, n)
    call solve_tdma(a, b, c, rhs_v, V_pg, n)

    pg_denom_u = sum(V_l * U_pg)
    pg_denom_v = sum(V_l * V_pg)
    if (abs(pg_denom_u) > 1.0e-30_dp) then
      Gx = -sum(V_l * U_star) / pg_denom_u
      U_star = U_star + Gx * U_pg
    end if
    if (abs(pg_denom_v) > 1.0e-30_dp) then
      Gy = -sum(V_l * V_star) / pg_denom_v
      V_star = V_star + Gy * V_pg
    end if

    U =  U_star * cos(f0 * dt) + V_star * sin(f0 * dt)
    V = -U_star * sin(f0 * dt) + V_star * cos(f0 * dt)
  end subroutine solve_momentum

  subroutine solve_heat_diffusion(T, Kh, F_surf, Qw, Q_sed, dt, dz, A_int, V_l, A_cont)
    real(dp), intent(inout) :: T(:)
    real(dp), intent(in)    :: Kh(:), F_surf, Qw(:), Q_sed, dt, dz, A_int(:), V_l(:), A_cont(:)

    integer(i4b) :: n, i
    real(dp)     :: a(size(T)), b(size(T)), c(size(T)), rhs(size(T))
    real(dp)     :: term, tu, td, S_sed

    n   = size(T)
    rhs = T
    a   = 0.0_dp; b = 0.0_dp; c = 0.0_dp

    do i = 1, n
      if (n == 1) then
        b(i)   = 1.0_dp
        rhs(i) = rhs(i) + (F_surf * A_int(1) * dt) / (rho_ref * C_pw * V_l(i))
      else if (i == 1) then
        term   = (Kh(1) * A_int(2) * dt) / (V_l(i) * dz)
        b(i)   = 1.0_dp + term
        c(i)   = -term
        rhs(i) = rhs(i) + (F_surf * A_int(1) * dt) / (rho_ref * C_pw * V_l(i))
      else if (i == n) then
        term = (Kh(n-1) * A_int(n) * dt) / (V_l(i) * dz)
        b(i) = 1.0_dp + term
        a(i) = -term
      else
        tu   = (Kh(i-1) * A_int(i)   * dt) / (V_l(i) * dz)
        td   = (Kh(i)   * A_int(i+1) * dt) / (V_l(i) * dz)
        b(i) = 1.0_dp + tu + td
        a(i) = -tu
        c(i) = -td
      end if
      S_sed  = (Q_sed * A_cont(i)) / V_l(i)
      rhs(i) = rhs(i) + (Qw(i) * dt) / (rho_ref * C_pw) + (S_sed * dt) / (rho_ref * C_pw)
    end do

    call solve_tdma(a, b, c, rhs, T, n)
  end subroutine solve_heat_diffusion

END MODULE eccc_lake_hydro
