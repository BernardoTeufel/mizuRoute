MODULE thermal_interface
! ==============================================================================
! Minimal public interface between mizuRoute and the self-contained thermal
! subsystem (lake hydrodynamics + stream temperature).
! ==============================================================================

  USE nrtype
  USE dataTypes,       ONLY: STRFLX, RCHTOPO, RCHPRP
  USE public_var,      ONLY: dt, LakeInputOption, realMissing, accumRunoff
  USE globalData,      ONLY: routeMethods, nRoutes, idxSUM
  USE eccc_lake_hydro, ONLY: step_lake_surface, step_lake_column, T_f
  USE thermal_state
  USE stream_temp,     ONLY: step_stream_temp

  implicit none

  private
  public :: thermal_pre_lake
  public :: thermal_post_lake
  public :: thermal_step_rch

CONTAINS

  ! --------------------------------------------------------------------------
  ! Return index of first non-SUM routing method so multi-method runs only
  ! advance physical lake state once per timestep.
  ! --------------------------------------------------------------------------
  pure function primary_lake_route_idx() result(idx_primary)
    integer(i4b) :: idx_primary, ix
    idx_primary = 1
    do ix = 1, nRoutes
      if (routeMethods(ix) /= accumRunoff) then
        idx_primary = ix
        exit
      end if
    end do
  end function primary_lake_route_idx

  ! --------------------------------------------------------------------------
  ! Called from lake_route.f90 BEFORE lake water balance: computes surface
  ! energy balance, ice/snow state, and evaporation rate -> RCHFLX%basinevapo.
  ! --------------------------------------------------------------------------
  subroutine thermal_pre_lake(is_main, segIndex, idxRoute, RPARAM_in, RCHFLX_out, ierr, message)
    logical(lgt), intent(in)    :: is_main
    integer(i4b), intent(in)    :: segIndex
    integer(i4b), intent(in)    :: idxRoute
    type(RCHPRP), intent(in)    :: RPARAM_in(:)
    type(STRFLX), intent(inout) :: RCHFLX_out(:)
    integer(i4b), intent(out)   :: ierr
    character(*), intent(out)   :: message

    integer(i4b) :: iSlot
    real(dp)     :: precip_ms

    ierr = 0
    message = 'thermal_pre_lake/'
    if (.not. is_thermal_sim) return
    if (idxRoute /= primary_lake_route_idx()) return

    iSlot = thermal_slot(is_main, segIndex)
    if (.not. thermRch(iSlot)%lake_active) return

    if (LakeInputOption == 0 .or. LakeInputOption == 2) then
      precip_ms = max(RCHFLX_out(segIndex)%basinprecip, 0.0_dp) / max(RPARAM_in(segIndex)%BASAREA, 1.0_dp)
    else
      precip_ms = 0.0_dp
    end if

    call step_lake_surface(thermRch(iSlot)%lpar, thermRch(iSlot)%lst, dt,           &
                           thermRch(iSlot)%air_temp,                               &
                           max(thermRch(iSlot)%sw_rad, 0.0_dp),                    &
                           max(thermRch(iSlot)%lw_rad, 0.0_dp),                    &
                           max(thermRch(iSlot)%sp_hum, 0.0_dp),                    &
                           max(thermRch(iSlot)%pressure, 1000.0_dp) * 0.01_dp,     & ! Pa -> hPa
                           max(thermRch(iSlot)%wind, 0.1_dp),                      &
                           precip_ms,                                              &
                           thermRch(iSlot)%F_surf_buf,                             &
                           thermRch(iSlot)%Q_sol_water_buf,                        &
                           thermRch(iSlot)%tau_x_buf,                              &
                           thermRch(iSlot)%tau_y_buf)

    ! Couple lake surface evaporation directly back into mizuRoute water balance
    RCHFLX_out(segIndex)%basinevapo = thermRch(iSlot)%lst%evap_rate_ms * thermRch(iSlot)%lpar%A_int(1)
  end subroutine thermal_pre_lake

  ! --------------------------------------------------------------------------
  ! Called from lake_route.f90 AFTER lake water balance & REACH_Q calculation:
  ! steps 1D hydrodynamics with upstream inflow temperature & sets outflow T.
  ! --------------------------------------------------------------------------
  subroutine thermal_post_lake(is_main, segIndex, idxRoute, q_upstream, NETOPO_in, RCHFLX_out, ierr, message)
    logical(lgt),  intent(in)    :: is_main
    integer(i4b),  intent(in)    :: segIndex
    integer(i4b),  intent(in)    :: idxRoute
    real(dp),      intent(in)    :: q_upstream
    type(RCHTOPO), intent(in)    :: NETOPO_in(:)
    type(STRFLX),  intent(in)    :: RCHFLX_out(:)
    integer(i4b),  intent(out)   :: ierr
    character(*),  intent(out)   :: message

    integer(i4b) :: iSlot, iSlot_up, iUps, iRch_ups, nUps
    real(dp)     :: H_up, Q_in_total, Q_lat, T_lat_C, T_in_K, T_out_C

    ierr = 0
    message = 'thermal_post_lake/'
    if (.not. is_thermal_sim) return

    iSlot = thermal_slot(is_main, segIndex)
    if (.not. thermRch(iSlot)%lake_active) return

    if (idxRoute == primary_lake_route_idx()) then
      nUps = size(NETOPO_in(segIndex)%UREACHI)
      H_up = 0.0_dp
      if (nUps > 0) then
        do iUps = 1, nUps
          iRch_ups = NETOPO_in(segIndex)%UREACHI(iUps)
          iSlot_up = thermal_slot(is_main, iRch_ups)
          H_up     = H_up + thermRch(iSlot_up)%heat_flux(idxRoute)
        end do
      end if

      Q_in_total = max(q_upstream, 0.0_dp)

      if (LakeInputOption == 1 .or. LakeInputOption == 2) then
        Q_lat = max(RCHFLX_out(segIndex)%BASIN_QR(1), 0.0_dp)
        if (Q_lat > 0.0_dp) then
          if (abs(thermRch(iSlot)%lat_temp - realMissing) > 1.0_dp .and. thermRch(iSlot)%lat_temp > -100.0_dp) then
            if (thermRch(iSlot)%lat_temp > 200.0_dp) then
              T_lat_C = max(thermRch(iSlot)%lat_temp - 273.15_dp, 0.0_dp)
            else
              T_lat_C = max(thermRch(iSlot)%lat_temp, 0.0_dp)
            end if
          else
            T_lat_C = max(thermRch(iSlot)%air_temp - 273.15_dp, 0.0_dp)
          end if
          H_up       = H_up + Q_lat * T_lat_C
          Q_in_total = Q_in_total + Q_lat
        end if
      end if

      if (Q_in_total > 1.0e-8_dp) then
        T_in_K = max(H_up / Q_in_total, 0.0_dp) + T_f
      else
        T_in_K = thermRch(iSlot)%lst%T_water(1)
      end if

      call step_lake_column(thermRch(iSlot)%lpar, thermRch(iSlot)%lst, dt, dt_hydro, &
                            Q_in_total, T_in_K,                                     &
                            RCHFLX_out(segIndex)%ROUTE(idxRoute)%REACH_VOL(1),      &
                            thermRch(iSlot)%F_surf_buf,                             &
                            thermRch(iSlot)%Q_sol_water_buf,                        &
                            thermRch(iSlot)%tau_x_buf,                              &
                            thermRch(iSlot)%tau_y_buf)

      thermRch(iSlot)%stream_swnet = thermRch(iSlot)%lst%F_sw_net
      thermRch(iSlot)%stream_lwnet = thermRch(iSlot)%lst%F_lw_net
      thermRch(iSlot)%stream_sh    = thermRch(iSlot)%lst%F_sens
      thermRch(iSlot)%stream_lh    = thermRch(iSlot)%lst%F_lat
      thermRch(iSlot)%stream_qnet  = thermRch(iSlot)%lst%F_sw_net + thermRch(iSlot)%lst%F_lw_net + &
                                     thermRch(iSlot)%lst%F_sens   + thermRch(iSlot)%lst%F_lat
    end if

    ! Set lake outflow temperature and advective heat flux for downstream river reaches
    T_out_C = max(thermRch(iSlot)%lst%T_water(1) - T_f, 0.0_dp)
    thermRch(iSlot)%water_temp(idxRoute)  = T_out_C
    thermRch(iSlot)%heat_flux(idxRoute)   = RCHFLX_out(segIndex)%ROUTE(idxRoute)%REACH_Q * T_out_C
    thermRch(iSlot)%heat_mass(:, idxRoute) = 0.0_dp
  end subroutine thermal_post_lake

  ! --------------------------------------------------------------------------
  ! Called from main_route.f90 per segment after routing: updates stream reach
  ! temperature (lakes were already updated in lake_route via thermal_post_lake).
  ! --------------------------------------------------------------------------
  subroutine thermal_step_rch(is_main, segIndex, idxRoute, NETOPO_in, RPARAM_in, RCHFLX_out, ierr, message)
    logical(lgt),  intent(in)  :: is_main
    integer(i4b),  intent(in)  :: segIndex
    integer(i4b),  intent(in)  :: idxRoute
    type(RCHTOPO), intent(in)  :: NETOPO_in(:)
    type(RCHPRP),  intent(in)  :: RPARAM_in(:)
    type(STRFLX),  intent(in)  :: RCHFLX_out(:)
    integer(i4b),  intent(out) :: ierr
    character(*),  intent(out) :: message

    integer(i4b) :: iSlot

    ierr = 0
    message = 'thermal_step_rch/'
    if (.not. is_thermal_sim) return

    iSlot = thermal_slot(is_main, segIndex)
    if (thermRch(iSlot)%is_lake) return

    call step_stream_temp(is_main, segIndex, idxRoute, NETOPO_in, RPARAM_in, RCHFLX_out, ierr, message)
  end subroutine thermal_step_rch

END MODULE thermal_interface
