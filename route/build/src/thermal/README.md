# Thermal Subsystem (Stream & Lake Temperature)

Self-contained stream and lake temperature module for `mizuRoute`, using the
1D hydrodynamical/thermodynamic/ice-snow core extracted from `ECCC_Lakecarbon`.

## Files
- `eccc_lake_hydro.f90`: Thread-safe 1D lake physics (radiation, Monin-Obukhov fluxes, snow/ice diffusion & flooding, MY2.2 turbulence, 1D momentum, heat diffusion, sediment heat, density-matched inflow).
- `thermal_state.f90`: Control options, HRU/reach forcing buffers, lake catalog, and per-reach/lake state types.
- `thermal_io.f90`: Forcing reader/remapper, MPI scatter/outlet exchange, and separate lake NetCDF reader.
- `stream_temp.f90`: Stream reach surface heat budget and advective heat routing.
- `thermal_pio.f90`: PIO history output (`*.thermal.h.*.nc`) and restart I/O (`*.thermal.r.*.nc`).
- `thermal_interface.f90`: Entry points called from `lake_route.f90` and `main_route.f90`.

## Control Options (TOML or legacy `<key>`)
- `is_thermal_sim` (bool, default `false`): Master switch.
- `dt_hydro` (real, default `60.0` s): Lake hydrodynamic substep.
- `dz_lake` (real, default `1.0` m): Lake vertical layer spacing.
- `z_tquv` (real, default `20.0` m): Reference height for atmospheric forcing.
- `fname_lake_therm` (str): Lake hypsometry & initial profile NetCDF file (in `ancil_dir` if relative).
- Required meteorological forcing variable names in `fname_qsim`:
  `vname_sw_rad` [W/m2], `vname_lw_rad` [W/m2], `vname_air_temp` [K],
  `vname_sp_hum` [kg/kg], `vname_pressure` [Pa], `vname_wind` [m/s].
  Optional: `vname_lat_temp` [degC or K] (defaults to `max(Tair - 273.15, 0)`).
- Optional restart/output flags:
  `fname_therm_state_in` (auto-derived from `fname_state_in` if omitted),
  `out_therm_water_temp`, `out_therm_stream_flux`, `out_therm_lake_sfc`,
  `out_therm_lake_ice`, `out_therm_lake_flux`, `out_therm_lake_prof` (all default `true`).

## Lake NetCDF Schema (`fname_lake_therm`)
Dimensions (configurable via `dname_lake_therm`, `dname_lev_therm`):
- `lake`: number of lakes
- `lev`: max hypsometry/profile levels

Variables (configurable via `vname_lake_*`):
- `lake_id(lake)`: segment ID matching `segId` (or `lakeId`) in network topology
- `lake_lat(lake)`: lake latitude [deg N]
- `lake_z(lake, lev)` (or 1D `(lev)`): depth from surface downward [m]
- `lake_area(lake, lev)`: horizontal cross-sectional area at depth `z` [m2]
- `lake_temp_init(lake, lev)`: initial water temperature [degC or K]
- Optional: `lake_init_ice(lake)` [m], `lake_init_snow(lake)` [m], `lake_n_bathy(lake)` [count]
