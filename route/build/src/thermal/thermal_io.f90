MODULE thermal_io
! ==============================================================================
! Thermal I/O, parameter initialization, forcing remapping, and MPI sync.
! Keeps all 6 atmospheric forcing arrays, lateral temperature, and separate
! lake NetCDF metadata isolated from main mizuRoute modules.
! ==============================================================================

  USE netcdf
  USE mpi
  USE nrtype
  USE public_var,      ONLY: iulog, ancil_dir, input_dir, charMissing, realMissing, &
                             integerMissing, is_remap, is_lake_sim, debug
  USE globalData,      ONLY: pid, nNodes, masterproc, mpicom_route, nHRU, nHRU_mainstem, &
                             nHRU_trib, hru_per_proc, nRch, nRch_mainstem, nRch_trib, &
                             nTribOutlet, rch_per_proc, nRoutes, NETOPO_main, NETOPO_trib, &
                             RCHFLX_trib, global_ix_main, local_ix_comm, tribOutlet_per_proc
  USE dataTypes,       ONLY: RCHTOPO, RCHPRP, runoff, remap, map_time, inFileInfo
  USE ncio_utils,      ONLY: get_nc_dim_len, check_variable
  USE mpi_utils,       ONLY: shr_mpi_bcast, shr_mpi_scatterV, shr_mpi_gatherV
  USE read_runoff,     ONLY: read_forcing_data
  USE process_remap_module, ONLY: remap_runoff, sort_flux
  USE eccc_lake_hydro, ONLY: init_lake_from_profile
  USE thermal_state

  implicit none

  private
  public :: thermal_init_forcing
  public :: thermal_init_lakes_and_states
  public :: thermal_get_hru_forcing
  public :: thermal_scatter_forcing
  public :: thermal_map_reach_forcing
  public :: thermal_comm_outlet

CONTAINS

  ! --------------------------------------------------------------------------
  ! Allocate global HRU thermal forcing buffers (called from model_setup)
  ! --------------------------------------------------------------------------
  subroutine thermal_init_forcing(nHRU_in, ierr, message)
    integer(i4b), intent(in)  :: nHRU_in
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    ierr = 0
    message = 'thermal_init_forcing/'

    if (.not. is_thermal_sim) return

    ! Validate required forcing variable names
    if (trim(vname_sw_rad) == trim(charMissing) .or. &
        trim(vname_lw_rad) == trim(charMissing) .or. &
        trim(vname_air_temp) == trim(charMissing) .or. &
        trim(vname_sp_hum) == trim(charMissing) .or. &
        trim(vname_pressure) == trim(charMissing) .or. &
        trim(vname_wind) == trim(charMissing)) then
      ierr = 20
      message = trim(message) // 'when is_thermal_sim=T, vname_sw_rad, vname_lw_rad, ' // &
                'vname_air_temp, vname_sp_hum, vname_pressure, and vname_wind must be set'
      return
    end if

    allocate(hru_swrad(nHRU_in), hru_lwrad(nHRU_in), hru_airtemp(nHRU_in), &
             hru_sphum(nHRU_in), hru_pres(nHRU_in), hru_wind(nHRU_in), stat=ierr)
    if (ierr /= 0) then
      message = trim(message) // 'allocation failure for HRU thermal forcing buffers'
      return
    end if
    hru_swrad   = realMissing
    hru_lwrad   = realMissing
    hru_airtemp = realMissing
    hru_sphum   = realMissing
    hru_pres    = realMissing
    hru_wind    = realMissing

    if (trim(vname_lat_temp) /= trim(charMissing)) then
      allocate(hru_lat_temp(nHRU_in), stat=ierr)
      if (ierr /= 0) then
        message = trim(message) // 'allocation failure for hru_lat_temp'
        return
      end if
      hru_lat_temp = realMissing
    end if
  end subroutine thermal_init_forcing

  ! --------------------------------------------------------------------------
  ! Read lake NetCDF catalog, broadcast via MPI, and initialize thermRch(:)
  ! --------------------------------------------------------------------------
  subroutine thermal_init_lakes_and_states(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    integer(i4b)          :: n_slots, i, iSlot
    character(len=strLen) :: cmessage
    logical(lgt)          :: has_lakes_local

    ierr = 0
    message = 'thermal_init_lakes_and_states/'

    if (.not. is_thermal_sim) return

    ! Ensure HRU forcing buffers exist on masterproc if initialized outside standalone
    if (masterproc .and. (.not. allocated(hru_swrad)) .and. nHRU > 0) then
      call thermal_init_forcing(nHRU, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if

    ! Allocate rank-local mainstem/trib HRU forcing arrays
    call alloc_rank_hru_arrays(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    ! Read lake NetCDF file on masterproc if lake simulation is enabled
    if (is_lake_sim) then
      if (trim(fname_lake_therm) == trim(charMissing)) then
        ! Check whether any lake segments actually exist in this rank/network
        has_lakes_local = .false.
        if (masterproc .and. allocated(NETOPO_main)) then
          if (any(NETOPO_main(:)%islake)) has_lakes_local = .true.
        end if
        if (allocated(NETOPO_trib)) then
          if (any(NETOPO_trib(:)%islake)) has_lakes_local = .true.
        end if
        call MPI_ALLREDUCE(MPI_IN_PLACE, has_lakes_local, 1, MPI_LOGICAL, MPI_LOR, mpicom_route, ierr)
        if (has_lakes_local) then
          ierr = 20
          message = trim(message) // 'is_lake_sim=T with lake segments present requires <fname_lake_therm>'
          return
        end if
      else
        if (masterproc) then
          call read_lake_nc_master(ierr, cmessage)
        end if
        call shr_mpi_bcast(ierr, cmessage)
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
        call bcast_lake_catalog(ierr, cmessage)
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      end if
    end if

    ! Allocate and initialize thermRch(:) matching RCHFLX_trib(:)
    n_slots = size(RCHFLX_trib)
    if (allocated(thermRch)) deallocate(thermRch)
    allocate(thermRch(n_slots), stat=ierr)
    if (ierr /= 0) then
      message = trim(message) // 'allocation failure for thermRch'
      return
    end if

    do i = 1, n_slots
      allocate(thermRch(i)%heat_mass(0:1, nRoutes), source=0.0_dp)
      allocate(thermRch(i)%heat_flux(nRoutes),     source=0.0_dp)
      allocate(thermRch(i)%water_temp(nRoutes),    source=0.0_dp)
    end do

    max_water_layers = 0

    ! Initialize mainstem + ghost slots on masterproc
    if (masterproc .and. nRch_mainstem > 0) then
      do i = 1, nRch_mainstem + nTribOutlet
        iSlot = thermal_slot(.true., i)
        call init_single_slot(NETOPO_main(i), thermRch(iSlot), ierr, cmessage)
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      end do
    end if

    ! Initialize tributary slots on every rank
    do i = 1, nRch_trib
      iSlot = thermal_slot(.false., i)
      call init_single_slot(NETOPO_trib(i), thermRch(iSlot), ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end do

    ! Global max vertical water layers across all MPI tasks for PIO 2D output/restart
    call MPI_ALLREDUCE(MPI_IN_PLACE, max_water_layers, 1, MPI_INTEGER, MPI_MAX, mpicom_route, ierr)
  end subroutine thermal_init_lakes_and_states

  subroutine init_single_slot(ntopo_seg, slot, ierr, message)
    type(RCHTOPO),        intent(in)    :: ntopo_seg
    type(therm_rch_type), intent(inout) :: slot
    integer(i4b),         intent(out)   :: ierr
    character(*),         intent(out)   :: message

    integer(i4b)          :: idx_lk, n_pts
    character(len=strLen) :: cmessage

    ierr = 0
    message = 'init_single_slot/'

    slot%reach_id = ntopo_seg%REACHID
    slot%is_lake  = (is_lake_sim .and. ntopo_seg%islake)

    if (.not. slot%is_lake) return

    idx_lk = find_lake_index(ntopo_seg%REACHID, ntopo_seg%lakeId)
    if (idx_lk == integerMissing) then
      write(message, '(A,I0)') trim(message) // 'lake segment missing from fname_lake_therm: REACHID=', ntopo_seg%REACHID
      ierr = 20
      return
    end if

    slot%lake_nc_idx = idx_lk
    n_pts = lake_nc_nlev(idx_lk)

    call init_lake_from_profile(lake_nc_z(1:n_pts, idx_lk),    &
                                lake_nc_area(1:n_pts, idx_lk), &
                                lake_nc_temp(1:n_pts, idx_lk), &
                                n_pts, dz_lake, lake_nc_lat(idx_lk), &
                                z_tquv, z_tquv,                &
                                lake_nc_ice(idx_lk),           &
                                lake_nc_snow(idx_lk),          &
                                slot%lpar, slot%lst, ierr, cmessage)
    if (ierr /= 0) then
      write(message, '(A,I0,2A)') trim(message) // 'REACHID=', ntopo_seg%REACHID, ': ', trim(cmessage)
      return
    end if

    allocate(slot%Q_sol_water_buf(slot%lpar%n_water), source=0.0_dp, stat=ierr)
    if (ierr /= 0) then
      message = trim(message) // 'allocation failure for Q_sol_water_buf'
      return
    end if

    slot%lake_active   = .true.
    slot%water_temp(:) = max(slot%lst%T_water(1) - 273.15_dp, 0.0_dp)
    max_water_layers   = max(max_water_layers, slot%lpar%n_water)
  end subroutine init_single_slot

  pure function find_lake_index(reach_id_in, lake_id_in) result(idx)
    integer(i4b), intent(in) :: reach_id_in, lake_id_in
    integer(i4b)             :: idx, k

    idx = integerMissing
    do k = 1, nLakes_nc
      if (lake_nc_id(k) == reach_id_in) then
        idx = k
        return
      end if
    end do
    if (lake_id_in /= integerMissing) then
      do k = 1, nLakes_nc
        if (lake_nc_id(k) == lake_id_in) then
          idx = k
          return
        end if
      end do
    end if
  end function find_lake_index

  ! --------------------------------------------------------------------------
  ! Resolve lake NetCDF path and read hypsometry, initial T profile, and lat
  ! --------------------------------------------------------------------------
  subroutine read_lake_nc_master(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    character(len=strLen) :: fpath, cmessage
    integer(i4b)          :: ncid, dimid_lake, dimid_lev, i, j

    ierr = 0
    message = 'read_lake_nc_master/'

    if (fname_lake_therm(1:1) == '/' .or. fname_lake_therm(1:1) == '\' .or. &
        (len_trim(fname_lake_therm) >= 2 .and. fname_lake_therm(2:2) == ':')) then
      fpath = trim(fname_lake_therm)
    else
      fpath = trim(ancil_dir) // trim(fname_lake_therm)
    end if

    call get_nc_dim_len(fpath, trim(dname_lake_therm), nLakes_nc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call get_nc_dim_len(fpath, trim(dname_lev_therm), max_lev_nc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    allocate(lake_nc_id(nLakes_nc), lake_nc_lat(nLakes_nc), &
             lake_nc_ice(nLakes_nc), lake_nc_snow(nLakes_nc), lake_nc_nlev(nLakes_nc), &
             lake_nc_z(max_lev_nc, nLakes_nc), lake_nc_area(max_lev_nc, nLakes_nc), &
             lake_nc_temp(max_lev_nc, nLakes_nc), stat=ierr)
    if (ierr /= 0) then
      message = trim(message) // 'allocation failure for lake_nc catalog'
      return
    end if

    ierr = nf90_open(trim(fpath), nf90_nowrite, ncid)
    if (ierr /= 0) then
      message = trim(message) // trim(nf90_strerror(ierr)) // '; file=' // trim(fpath)
      return
    end if

    ierr = nf90_inq_dimid(ncid, trim(dname_lake_therm), dimid_lake)
    if (ierr /= 0) then; message = trim(message) // trim(nf90_strerror(ierr)); call nc_close_safe(ncid); return; end if
    ierr = nf90_inq_dimid(ncid, trim(dname_lev_therm), dimid_lev)
    if (ierr /= 0) then; message = trim(message) // trim(nf90_strerror(ierr)); call nc_close_safe(ncid); return; end if

    call read_1d_int_var(ncid, trim(vname_lake_id), lake_nc_id, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if

    call read_1d_dp_var(ncid, trim(vname_lake_lat), lake_nc_lat, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if

    call read_lake_2d_or_1d(ncid, trim(vname_lake_z), dimid_lev, dimid_lake, lake_nc_z, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if

    call read_lake_2d_or_1d(ncid, trim(vname_lake_area), dimid_lev, dimid_lake, lake_nc_area, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if

    call read_lake_2d_or_1d(ncid, trim(vname_lake_temp), dimid_lev, dimid_lake, lake_nc_temp, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if

    if (check_variable(ncid, trim(vname_lake_ice))) then
      call read_1d_dp_var(ncid, trim(vname_lake_ice), lake_nc_ice, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if
    else
      lake_nc_ice = 0.0_dp
    end if

    if (check_variable(ncid, trim(vname_lake_snow))) then
      call read_1d_dp_var(ncid, trim(vname_lake_snow), lake_nc_snow, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if
    else
      lake_nc_snow = 0.0_dp
    end if

    if (check_variable(ncid, trim(vname_lake_nlev))) then
      call read_1d_int_var(ncid, trim(vname_lake_nlev), lake_nc_nlev, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); call nc_close_safe(ncid); return; end if
    else
      do i = 1, nLakes_nc
        lake_nc_nlev(i) = 0
        do j = 1, max_lev_nc
          if (lake_nc_z(j, i) /= lake_nc_z(j, i)) exit ! NaN check
          if (lake_nc_z(j, i) < 0.0_dp .or. lake_nc_z(j, i) > 1.0e10_dp) exit
          if (lake_nc_area(j, i) < 0.0_dp .or. lake_nc_area(j, i) > 1.0e20_dp) exit
          if (j > 1) then
            if (lake_nc_z(j, i) <= lake_nc_z(j-1, i)) exit
          end if
          lake_nc_nlev(i) = j
        end do
      end do
    end if

    ierr = nf90_close(ncid)
    if (ierr /= 0) then
      message = trim(message) // trim(nf90_strerror(ierr))
      return
    end if
  end subroutine read_lake_nc_master

  subroutine nc_close_safe(ncid)
    integer(i4b), intent(in) :: ncid
    integer(i4b) :: istat
    istat = nf90_close(ncid)
  end subroutine nc_close_safe

  subroutine read_1d_int_var(ncid, vname, out_arr, ierr, message)
    integer(i4b), intent(in)  :: ncid
    character(*), intent(in)  :: vname
    integer(i4b), intent(out) :: out_arr(:)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message
    integer(i4b) :: varid

    ierr = nf90_inq_varid(ncid, trim(vname), varid)
    if (ierr /= 0) then; message = trim(nf90_strerror(ierr)) // ' var=' // trim(vname); return; end if
    ierr = nf90_get_var(ncid, varid, out_arr)
    if (ierr /= 0) then; message = trim(nf90_strerror(ierr)) // ' var=' // trim(vname); return; end if
  end subroutine read_1d_int_var

  subroutine read_1d_dp_var(ncid, vname, out_arr, ierr, message)
    integer(i4b), intent(in)  :: ncid
    character(*), intent(in)  :: vname
    real(dp),     intent(out) :: out_arr(:)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message
    integer(i4b) :: varid

    ierr = nf90_inq_varid(ncid, trim(vname), varid)
    if (ierr /= 0) then; message = trim(nf90_strerror(ierr)) // ' var=' // trim(vname); return; end if
    ierr = nf90_get_var(ncid, varid, out_arr)
    if (ierr /= 0) then; message = trim(nf90_strerror(ierr)) // ' var=' // trim(vname); return; end if
  end subroutine read_1d_dp_var

  ! Reads either 1D(lev) or 2D(lev,lake)/(lake,lev) into out_arr(max_lev_nc, nLakes_nc)
  subroutine read_lake_2d_or_1d(ncid, vname, dimid_lev, dimid_lake, out_arr, ierr, message)
    integer(i4b), intent(in)  :: ncid, dimid_lev, dimid_lake
    character(*), intent(in)  :: vname
    real(dp),     intent(out) :: out_arr(:,:)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    integer(i4b)          :: varid, ndims, dimids(2), i
    real(dp), allocatable :: buf1d(:), buf2d(:,:)

    ierr = nf90_inq_varid(ncid, trim(vname), varid)
    if (ierr /= 0) then; message = trim(nf90_strerror(ierr)) // ' var=' // trim(vname); return; end if

    ierr = nf90_inquire_variable(ncid, varid, ndims=ndims, dimids=dimids)
    if (ierr /= 0) then; message = trim(nf90_strerror(ierr)) // ' var=' // trim(vname); return; end if

    if (ndims == 1) then
      allocate(buf1d(max_lev_nc), stat=ierr)
      if (ierr /= 0) then; message = 'allocation failure'; return; end if
      ierr = nf90_get_var(ncid, varid, buf1d)
      if (ierr /= 0) then; message = trim(nf90_strerror(ierr)); deallocate(buf1d); return; end if
      do i = 1, nLakes_nc
        out_arr(:, i) = buf1d
      end do
      deallocate(buf1d)
    else if (ndims == 2) then
      if (dimids(1) == dimid_lev .and. dimids(2) == dimid_lake) then
        ierr = nf90_get_var(ncid, varid, out_arr)
        if (ierr /= 0) then; message = trim(nf90_strerror(ierr)); return; end if
      else if (dimids(1) == dimid_lake .and. dimids(2) == dimid_lev) then
        allocate(buf2d(nLakes_nc, max_lev_nc), stat=ierr)
        if (ierr /= 0) then; message = 'allocation failure'; return; end if
        ierr = nf90_get_var(ncid, varid, buf2d)
        if (ierr /= 0) then; message = trim(nf90_strerror(ierr)); deallocate(buf2d); return; end if
        out_arr = transpose(buf2d)
        deallocate(buf2d)
      else
        ierr = 20
        message = 'unexpected dimension order for variable ' // trim(vname)
      end if
    else
      ierr = 20
      message = 'expected 1D or 2D variable for ' // trim(vname)
    end if
  end subroutine read_lake_2d_or_1d

  subroutine bcast_lake_catalog(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message
    character(len=strLen) :: cmessage
    integer(i4b) :: n_tot

    ierr = 0
    message = 'bcast_lake_catalog/'

    call shr_mpi_bcast(nLakes_nc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(cmessage); return; end if
    call shr_mpi_bcast(max_lev_nc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(cmessage); return; end if
    if (nLakes_nc <= 0 .or. max_lev_nc <= 0) return

    if (.not. masterproc) then
      allocate(lake_nc_id(nLakes_nc), lake_nc_lat(nLakes_nc), &
               lake_nc_ice(nLakes_nc), lake_nc_snow(nLakes_nc), lake_nc_nlev(nLakes_nc), &
               lake_nc_z(max_lev_nc, nLakes_nc), lake_nc_area(max_lev_nc, nLakes_nc), &
               lake_nc_temp(max_lev_nc, nLakes_nc), stat=ierr)
      if (ierr /= 0) then; message = trim(message) // 'allocation failure on worker'; return; end if
    end if

    call shr_mpi_bcast(lake_nc_id,   ierr, cmessage); if (ierr /= 0) then; message = trim(cmessage); return; end if
    call shr_mpi_bcast(lake_nc_lat,  ierr, cmessage); if (ierr /= 0) then; message = trim(cmessage); return; end if
    call shr_mpi_bcast(lake_nc_ice,  ierr, cmessage); if (ierr /= 0) then; message = trim(cmessage); return; end if
    call shr_mpi_bcast(lake_nc_snow, ierr, cmessage); if (ierr /= 0) then; message = trim(cmessage); return; end if
    call shr_mpi_bcast(lake_nc_nlev, ierr, cmessage); if (ierr /= 0) then; message = trim(cmessage); return; end if

    n_tot = max_lev_nc * nLakes_nc
    call MPI_BCAST(lake_nc_z,    n_tot, MPI_DOUBLE_PRECISION, 0, mpicom_route, ierr)
    call MPI_BCAST(lake_nc_area, n_tot, MPI_DOUBLE_PRECISION, 0, mpicom_route, ierr)
    call MPI_BCAST(lake_nc_temp, n_tot, MPI_DOUBLE_PRECISION, 0, mpicom_route, ierr)
  end subroutine bcast_lake_catalog

  subroutine alloc_rank_hru_arrays(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    ierr = 0
    message = 'alloc_rank_hru_arrays/'

    if (masterproc .and. nHRU_mainstem > 0) then
      allocate(hru_swrad_main(nHRU_mainstem), hru_lwrad_main(nHRU_mainstem), &
               hru_airtemp_main(nHRU_mainstem), hru_sphum_main(nHRU_mainstem), &
               hru_pres_main(nHRU_mainstem), hru_wind_main(nHRU_mainstem), &
               hru_lat_temp_main(nHRU_mainstem), source=0.0_dp, stat=ierr)
      if (ierr /= 0) then; message = trim(message) // 'mainstem HRU allocation error'; return; end if
    end if

    allocate(hru_swrad_trib(nHRU_trib), hru_lwrad_trib(nHRU_trib), &
             hru_airtemp_trib(nHRU_trib), hru_sphum_trib(nHRU_trib), &
             hru_pres_trib(nHRU_trib), hru_wind_trib(nHRU_trib), &
             hru_lat_temp_trib(nHRU_trib), source=0.0_dp, stat=ierr)
    if (ierr /= 0) then; message = trim(message) // 'tributary HRU allocation error'; return; end if
  end subroutine alloc_rank_hru_arrays

  ! --------------------------------------------------------------------------
  ! Read & remap/sort the 6 meteorological forcing variables (plus optional T_lat)
  ! --------------------------------------------------------------------------
  subroutine thermal_get_hru_forcing(inFileInfo_ro, tmap_sim_ro, runoff_data, remap_data, ierr, message)
    type(inFileInfo), intent(in)    :: inFileInfo_ro(:)
    type(map_time),   intent(in)    :: tmap_sim_ro
    type(runoff),     intent(inout) :: runoff_data
    type(remap),      intent(in)    :: remap_data
    integer(i4b),     intent(out)   :: ierr
    character(*),     intent(out)   :: message

    character(len=strLen) :: cmessage

    ierr = 0
    message = 'thermal_get_hru_forcing/'
    if (.not. is_thermal_sim) return

    call read_map_single_forcing(inFileInfo_ro, vname_sw_rad, tmap_sim_ro, runoff_data, &
                                 remap_data, .true., hru_swrad, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call read_map_single_forcing(inFileInfo_ro, vname_lw_rad, tmap_sim_ro, runoff_data, &
                                 remap_data, .true., hru_lwrad, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call read_map_single_forcing(inFileInfo_ro, vname_air_temp, tmap_sim_ro, runoff_data, &
                                 remap_data, .false., hru_airtemp, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call read_map_single_forcing(inFileInfo_ro, vname_sp_hum, tmap_sim_ro, runoff_data, &
                                 remap_data, .true., hru_sphum, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call read_map_single_forcing(inFileInfo_ro, vname_pressure, tmap_sim_ro, runoff_data, &
                                 remap_data, .true., hru_pres, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call read_map_single_forcing(inFileInfo_ro, vname_wind, tmap_sim_ro, runoff_data, &
                                 remap_data, .true., hru_wind, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    if (trim(vname_lat_temp) /= trim(charMissing)) then
      call read_map_single_forcing(inFileInfo_ro, vname_lat_temp, tmap_sim_ro, runoff_data, &
                                   remap_data, .false., hru_lat_temp, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if
  end subroutine thermal_get_hru_forcing

  subroutine read_map_single_forcing(inFileInfo_ro, vname, tmap_sim_ro, runoff_data, remap_data, &
                                     remove_negatives, out_hru, ierr, message)
    type(inFileInfo), intent(in)    :: inFileInfo_ro(:)
    character(*),     intent(in)    :: vname
    type(map_time),   intent(in)    :: tmap_sim_ro
    type(runoff),     intent(inout) :: runoff_data
    type(remap),      intent(in)    :: remap_data
    logical(lgt),     intent(in)    :: remove_negatives
    real(dp),         intent(out)   :: out_hru(:)
    integer(i4b),     intent(out)   :: ierr
    character(*),     intent(out)   :: message
    character(len=strLen) :: cmessage

    ierr = 0
    message = 'read_map_single_forcing/'

    call read_forcing_data(inFileInfo_ro, trim(vname), tmap_sim_ro, runoff_data, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    if (is_remap) then
      call remap_runoff(runoff_data, remap_data, out_hru, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    else
      call sort_flux(runoff_data%hru_id, runoff_data%hru_ix, runoff_data%sim, &
                     remove_negatives, out_hru, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if
  end subroutine read_map_single_forcing

  ! --------------------------------------------------------------------------
  ! Scatter HRU thermal forcing from masterproc to mainstem & worker ranks
  ! --------------------------------------------------------------------------
  subroutine thermal_scatter_forcing(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    real(dp)              :: local_buf(nHRU)
    character(len=strLen) :: cmessage
    logical(lgt)          :: has_lat_temp

    ierr = 0
    message = 'thermal_scatter_forcing/'
    if (.not. is_thermal_sim) return

    has_lat_temp = (trim(vname_lat_temp) /= trim(charMissing))

    call scatter_one_hru(hru_swrad,   hru_swrad_main,   hru_swrad_trib,   local_buf, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call scatter_one_hru(hru_lwrad,   hru_lwrad_main,   hru_lwrad_trib,   local_buf, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call scatter_one_hru(hru_airtemp, hru_airtemp_main, hru_airtemp_trib, local_buf, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call scatter_one_hru(hru_sphum,   hru_sphum_main,   hru_sphum_trib,   local_buf, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call scatter_one_hru(hru_pres,    hru_pres_main,    hru_pres_trib,    local_buf, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call scatter_one_hru(hru_wind,    hru_wind_main,    hru_wind_trib,    local_buf, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    if (has_lat_temp) then
      call scatter_one_hru(hru_lat_temp, hru_lat_temp_main, hru_lat_temp_trib, local_buf, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    else
      if (masterproc .and. nHRU_mainstem > 0) hru_lat_temp_main = realMissing
      hru_lat_temp_trib = realMissing
    end if
  end subroutine thermal_scatter_forcing

  subroutine scatter_one_hru(global_hru, main_hru, trib_hru, buf, ierr, message)
    real(dp), allocatable, intent(in)    :: global_hru(:)
    real(dp), allocatable, intent(inout) :: main_hru(:)
    real(dp), allocatable, intent(inout) :: trib_hru(:)
    real(dp),              intent(inout) :: buf(nHRU)
    integer(i4b),          intent(out)   :: ierr
    character(*),          intent(out)   :: message
    character(len=strLen) :: cmessage

    ierr = 0
    message = 'scatter_one_hru/'
    if (masterproc) then
      buf(1:nHRU) = global_hru(1:nHRU)
      if (nHRU_mainstem > 0) main_hru(1:nHRU_mainstem) = buf(1:nHRU_mainstem)
    end if
    call shr_mpi_scatterV(buf(nHRU_mainstem+1:nHRU), hru_per_proc(0:nNodes-1), trib_hru, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
  end subroutine scatter_one_hru

  ! --------------------------------------------------------------------------
  ! Area-weight HRU forcing (intensive quantities: W/m2, K, kg/kg, Pa, m/s)
  ! directly to each segment without scaling by BASAREA or length_conv.
  ! --------------------------------------------------------------------------
  subroutine thermal_map_reach_forcing(is_main, ixRchProcessed, NETOPO_in, ierr, message)
    logical(lgt),  intent(in)  :: is_main
    integer(i4b),  intent(in)  :: ixRchProcessed(:)
    type(RCHTOPO), intent(in)  :: NETOPO_in(:)
    integer(i4b),  intent(out) :: ierr
    character(*),  intent(out) :: message

    integer(i4b) :: iSeg, jSeg, iSlot, iHRU, nContrib
    real(dp)     :: wsum, w
    real(dp)     :: s_sw, s_lw, s_ta, s_qa, s_ps, s_ws, s_lt
    logical(lgt) :: has_lat_temp

    ierr = 0
    message = 'thermal_map_reach_forcing/'
    if (.not. is_thermal_sim) return

    has_lat_temp = (trim(vname_lat_temp) /= trim(charMissing))

    if (is_main) then
      call map_reach_loop(hru_swrad_main, hru_lwrad_main, hru_airtemp_main, hru_sphum_main, &
                          hru_pres_main, hru_wind_main, hru_lat_temp_main)
    else
      call map_reach_loop(hru_swrad_trib, hru_lwrad_trib, hru_airtemp_trib, hru_sphum_trib, &
                          hru_pres_trib, hru_wind_trib, hru_lat_temp_trib)
    end if

  contains
    subroutine map_reach_loop(f_sw, f_lw, f_ta, f_qa, f_ps, f_ws, f_lt)
      real(dp), intent(in) :: f_sw(:), f_lw(:), f_ta(:), f_qa(:), f_ps(:), f_ws(:), f_lt(:)

      do iSeg = 1, size(ixRchProcessed)
        jSeg     = ixRchProcessed(iSeg)
        iSlot    = thermal_slot(is_main, jSeg)
        nContrib = size(NETOPO_in(jSeg)%HRUID)
        if (nContrib <= 0) cycle

        wsum = 0.0_dp
        s_sw = 0.0_dp; s_lw = 0.0_dp; s_ta = 0.0_dp
        s_qa = 0.0_dp; s_ps = 0.0_dp; s_ws = 0.0_dp
        s_lt = 0.0_dp

        do iHRU = 1, nContrib
          w    = NETOPO_in(jSeg)%HRUWGT(iHRU)
          wsum = wsum + w
          associate(idx => NETOPO_in(jSeg)%HRUIX(iHRU))
            s_sw = s_sw + w * f_sw(idx)
            s_lw = s_lw + w * f_lw(idx)
            s_ta = s_ta + w * f_ta(idx)
            s_qa = s_qa + w * f_qa(idx)
            s_ps = s_ps + w * f_ps(idx)
            s_ws = s_ws + w * f_ws(idx)
            if (has_lat_temp) s_lt = s_lt + w * f_lt(idx)
          end associate
        end do

        if (wsum > 0.0_dp) then
          thermRch(iSlot)%sw_rad   = s_sw / wsum
          thermRch(iSlot)%lw_rad   = s_lw / wsum
          thermRch(iSlot)%air_temp = s_ta / wsum
          thermRch(iSlot)%sp_hum   = s_qa / wsum
          thermRch(iSlot)%pressure = s_ps / wsum
          thermRch(iSlot)%wind     = s_ws / wsum
          if (has_lat_temp) then
            thermRch(iSlot)%lat_temp = s_lt / wsum
          else
            thermRch(iSlot)%lat_temp = realMissing
          end if
        end if
      end do
    end subroutine map_reach_loop
  end subroutine thermal_map_reach_forcing

  ! --------------------------------------------------------------------------
  ! Gather heat_flux and water_temp from tributary outlets into mainstem ghost
  ! reaches on masterproc (mirrors mpi_comm_river_flux in mpi_process.f90).
  ! --------------------------------------------------------------------------
  subroutine thermal_comm_outlet(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    integer(i4b)          :: nSeg, iSeg, jSeg, ix
    real(dp), allocatable :: flux_local(:), temp_local(:), flux_glob(:), temp_glob(:)
    character(len=strLen) :: cmessage

    ierr = 0
    message = 'thermal_comm_outlet/'
    if (.not. is_thermal_sim) return
    if (nRch_mainstem <= 0) return

    nSeg = sum(tribOutlet_per_proc)
    if (nSeg <= 0) return

    allocate(flux_local(tribOutlet_per_proc(pid)), temp_local(tribOutlet_per_proc(pid)), stat=ierr)
    if (ierr /= 0) then; message = trim(message) // 'allocation failure for local buffers'; return; end if

    do ix = 1, nRoutes
      do iSeg = 1, tribOutlet_per_proc(pid)
        jSeg = thermal_slot(.false., local_ix_comm(iSeg))
        flux_local(iSeg) = thermRch(jSeg)%heat_flux(ix)
        temp_local(iSeg) = thermRch(jSeg)%water_temp(ix)
      end do

      call shr_mpi_gatherV(flux_local, tribOutlet_per_proc(0:nNodes-1), flux_glob, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      call shr_mpi_gatherV(temp_local, tribOutlet_per_proc(0:nNodes-1), temp_glob, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

      if (masterproc) then
        do iSeg = 1, nSeg
          jSeg = global_ix_main(iSeg)
          thermRch(jSeg)%heat_flux(ix)  = flux_glob(iSeg)
          thermRch(jSeg)%water_temp(ix) = temp_glob(iSeg)
        end do
      end if
    end do

    deallocate(flux_local, temp_local)
    if (allocated(flux_glob)) deallocate(flux_glob)
    if (allocated(temp_glob)) deallocate(temp_glob)
  end subroutine thermal_comm_outlet

END MODULE thermal_io
