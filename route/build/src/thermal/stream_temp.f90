MODULE stream_temp
! ==============================================================================
! Stream reach surface energy balance and advective heat routing.
! Thread-safe per-reach implementation for OpenMP tributary/mainstem routing.
! ==============================================================================

  USE nrtype
  USE dataTypes,     ONLY: STRFLX, RCHTOPO, RCHPRP
  USE public_var,    ONLY: dt, hw_drain_point, realMissing
  USE hydraulic,     ONLY: flow_depth, flow_area, Btop
  USE thermal_state

  implicit none

  private
  public :: step_stream_temp

  integer(i4b), parameter :: top_reach    = 1
  integer(i4b), parameter :: bottom_reach = 2
  real(dp),     parameter :: rho_cp_w     = 4.184e6_dp  ! Volumetric heat capacity of water [J/m3/K]

CONTAINS

  ! --------------------------------------------------------------------------
  ! Advance stream temperature and heat budget for one river reach segment.
  ! --------------------------------------------------------------------------
  subroutine step_stream_temp(is_main, segIndex, idxRoute, NETOPO_in, RPARAM_in, RCHFLX_out, ierr, message)
    logical(lgt),  intent(in)    :: is_main
    integer(i4b),  intent(in)    :: segIndex
    integer(i4b),  intent(in)    :: idxRoute
    type(RCHTOPO), intent(in)    :: NETOPO_in(:)
    type(RCHPRP),  intent(in)    :: RPARAM_in(:)
    type(STRFLX),  intent(in)    :: RCHFLX_out(:)
    integer(i4b),  intent(out)   :: ierr
    character(*),  intent(out)   :: message

    integer(i4b) :: iSlot, iSlot_up, nUps, iUps, iRch_ups
    real(dp)     :: H_upstream, H_lat, H_lat_bot, Q_lat, T_lat_C
    real(dp)     :: Qbar, Ybar, Asfc, reach_vol, reach_mass, reach_mass_post
    real(dp)     :: Twater_C, Twater_K, Psat, Qwater, SWnet, LWnet, Weff, SHflx, LHflx, Qsfc, beta
    real(dp)     :: h_eff, dT_raw, dT, T_chan, Q_adv, H_adv_out, max_out_H

    ierr = 0
    message = 'step_stream_temp/'

    iSlot = thermal_slot(is_main, segIndex)
    if (thermRch(iSlot)%is_lake) return

    nUps = count(NETOPO_in(segIndex)%goodBas)

    ! 1. Upstream heat flux [degC * m3/s]
    H_upstream = 0.0_dp
    if (nUps > 0) then
      do iUps = 1, size(NETOPO_in(segIndex)%UREACHI)
        if (.not. NETOPO_in(segIndex)%goodBas(iUps)) cycle
        iRch_ups = NETOPO_in(segIndex)%UREACHI(iUps)
        iSlot_up = thermal_slot(is_main, iRch_ups)
        H_upstream = H_upstream + thermRch(iSlot_up)%heat_flux(idxRoute)
      end do
    end if

    ! 2. Lateral inflow heat flux [degC * m3/s]
    Q_lat = max(RCHFLX_out(segIndex)%BASIN_QR(1), 0.0_dp)
    if (abs(thermRch(iSlot)%lat_temp - realMissing) > 1.0_dp .and. thermRch(iSlot)%lat_temp > -100.0_dp) then
      if (thermRch(iSlot)%lat_temp > 200.0_dp) then
        T_lat_C = max(thermRch(iSlot)%lat_temp - 273.15_dp, 0.0_dp)
      else
        T_lat_C = max(thermRch(iSlot)%lat_temp, 0.0_dp)
      end if
    else
      T_lat_C = max(thermRch(iSlot)%air_temp - 273.15_dp, 0.0_dp)
    end if
    H_lat = Q_lat * T_lat_C

    if (nUps == 0) then
      if (hw_drain_point == top_reach) then
        H_upstream = H_lat
        H_lat_bot  = 0.0_dp
      else
        H_upstream = 0.0_dp
        H_lat_bot  = H_lat
      end if
    else
      H_lat_bot = H_lat
    end if

    ! 3. Channel hydraulics and surface energy exchange
    Qbar = RCHFLX_out(segIndex)%ROUTE(idxRoute)%REACH_Q
    thermRch(iSlot)%heat_mass(0, idxRoute) = thermRch(iSlot)%heat_mass(1, idxRoute)

    if (nUps > 0 .or. hw_drain_point == top_reach) then
      associate(S         => RPARAM_in(segIndex)%R_SLOPE,    &
                n         => RPARAM_in(segIndex)%R_MAN_N,    &
                bt        => RPARAM_in(segIndex)%R_WIDTH,    &
                bankDepth => RPARAM_in(segIndex)%R_DEPTH,    &
                zc        => RPARAM_in(segIndex)%SIDE_SLOPE, &
                zf        => RPARAM_in(segIndex)%FLDP_SLOPE, &
                L         => RPARAM_in(segIndex)%RLENGTH)

        Ybar = flow_depth(Qbar, bt, zc, S, n, zf=zf, bankDepth=bankDepth)
        Asfc = Btop(Ybar, bt, zc, zf=zf, bankDepth=bankDepth) * L

        reach_vol = RCHFLX_out(segIndex)%ROUTE(idxRoute)%REACH_INFLOW * dt + &
                    RCHFLX_out(segIndex)%ROUTE(idxRoute)%REACH_VOL(0)
        if (reach_vol <= 1.0e-10_dp .and. Qbar > 1.0e-10_dp) then
          reach_vol = flow_area(Ybar, bt, zc, zf=zf, bankDepth=bankDepth) * L + &
                      RCHFLX_out(segIndex)%ROUTE(idxRoute)%REACH_INFLOW * dt
        end if

        reach_mass = H_upstream * dt + thermRch(iSlot)%heat_mass(0, idxRoute)

        if (reach_vol > 1.0e-10_dp .and. Asfc > 1.0e-10_dp) then
          Twater_C = max(reach_mass / reach_vol, 0.0_dp)
          Twater_K = Twater_C + 273.15_dp

          ! Avoid artificial thermal spikes in very shallow reaches (< 0.5 m)
          if (reach_vol / Asfc < 0.5_dp) Asfc = reach_vol / 0.5_dp
          h_eff = max(reach_vol / Asfc, 0.5_dp)

          associate(SWin => max(thermRch(iSlot)%sw_rad,   0.0_dp),   &
                    LWin => max(thermRch(iSlot)%lw_rad,   0.0_dp),   &
                    Tair => thermRch(iSlot)%air_temp,                &
                    Qair => max(thermRch(iSlot)%sp_hum,   0.0_dp),   &
                    Pair => max(thermRch(iSlot)%pressure, 1000.0_dp),&
                    Wspd => max(thermRch(iSlot)%wind,     0.0_dp))

            Psat   = 610.78_dp * exp(17.27_dp * (Twater_K - 273.15_dp) / max(Twater_K - 35.85_dp, 1.0_dp))
            Qwater = (0.622_dp * Psat) / max(Pair - Psat, 100.0_dp)

            SWnet = SWin * 0.9_dp
            LWnet = 0.98_dp * (LWin - 5.67e-8_dp * (Twater_K**4))

            Weff = Wspd
            if (Twater_K > Tair) Weff = sqrt(Wspd * Wspd + ((Twater_K - Tair)**2) / 100.0_dp)

            SHflx = 1.23_dp * Weff * (Tair - Twater_K)
            LHflx = 3060.0_dp * Weff * (Qair - Qwater)
            Qsfc  = SWnet + LWnet + SHflx + LHflx

            beta   = 4.53_dp + 2.19_dp * Wspd
            dT_raw = (Qsfc * Asfc * dt) / (rho_cp_w * reach_vol)
            dT     = dT_raw / (1.0_dp + (beta * dt) / (rho_cp_w * h_eff))

            thermRch(iSlot)%stream_swnet = SWnet
            thermRch(iSlot)%stream_lwnet = LWnet
            thermRch(iSlot)%stream_sh    = SHflx
            thermRch(iSlot)%stream_lh    = LHflx
            thermRch(iSlot)%stream_qnet  = Qsfc

            reach_mass_post = max(reach_mass + dT * reach_vol, 0.0_dp)
            T_chan = min(max(reach_mass_post / reach_vol, 0.0_dp), 50.0_dp)
          end associate

          if (nUps == 0 .and. hw_drain_point == top_reach) then
            Q_adv = max(Qbar, 0.0_dp)
          else
            Q_adv = max(Qbar - Q_lat, 0.0_dp)
          end if

          H_adv_out = Q_adv * T_chan
          max_out_H = max(reach_mass_post / dt, 0.0_dp)
          if (H_adv_out > max_out_H) H_adv_out = max_out_H

          thermRch(iSlot)%heat_mass(1, idxRoute) = max(reach_mass_post - H_adv_out * dt, 0.0_dp)
          thermRch(iSlot)%heat_flux(idxRoute)    = H_adv_out + H_lat_bot
        else
          thermRch(iSlot)%heat_mass(1, idxRoute) = 0.0_dp
          thermRch(iSlot)%heat_flux(idxRoute)    = H_lat_bot
          thermRch(iSlot)%stream_swnet = 0.0_dp
          thermRch(iSlot)%stream_lwnet = 0.0_dp
          thermRch(iSlot)%stream_sh    = 0.0_dp
          thermRch(iSlot)%stream_lh    = 0.0_dp
          thermRch(iSlot)%stream_qnet  = 0.0_dp
        end if
      end associate
    else
      ! Headwater pouring runoff directly to bottom of reach
      thermRch(iSlot)%heat_mass(1, idxRoute) = 0.0_dp
      thermRch(iSlot)%heat_flux(idxRoute)    = H_lat_bot
      thermRch(iSlot)%stream_swnet = 0.0_dp
      thermRch(iSlot)%stream_lwnet = 0.0_dp
      thermRch(iSlot)%stream_sh    = 0.0_dp
      thermRch(iSlot)%stream_lh    = 0.0_dp
      thermRch(iSlot)%stream_qnet  = 0.0_dp
    end if

    if (Qbar > 1.0e-10_dp) then
      thermRch(iSlot)%water_temp(idxRoute) = min(max(thermRch(iSlot)%heat_flux(idxRoute) / Qbar, 0.0_dp), 50.0_dp)
    else
      thermRch(iSlot)%water_temp(idxRoute) = max(thermRch(iSlot)%air_temp - 273.15_dp, 0.0_dp)
    end if

  end subroutine step_stream_temp

END MODULE stream_temp
