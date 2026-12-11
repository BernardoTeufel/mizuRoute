MODULE thermal_pio
! ==============================================================================
! Thermal history NetCDF output and restart NetCDF read/write via PIO/NetCDF.
! Writes <case_name>.thermal.h.<stamp>.nc and <case_name>.thermal.r.<stamp>.nc
! synchronized with mizuRoute's main output and restart cadence.
! ==============================================================================

  USE netcdf
  USE mpi
  USE nrtype
  USE public_var,      ONLY: iulog, output_dir, restart_dir, case_name, calendar, &
                             time_units, newFileFrequency, histTimeStamp_offset,   &
                             pio_typename, pio_netcdf_format, realMissing, charMissing, &
                             integerMissing, accumRunoff
  USE globalData,      ONLY: pid, nNodes, masterproc, mpicom_route, pioSystem,     &
                             nRch, nRch_mainstem, nRch_trib, nTribOutlet,          &
                             rch_per_proc, reachID, nRoutes, routeMethods,         &
                             ioDesc_rch_float, ioDesc_rch_double,                  &
                             simDatetime, hfileout, rfileout, sec2tunit,           &
                             version, gitBranch, gitHash
  USE datetime_data,   ONLY: datetime
  USE pio_utils
  USE pio_decomp_data, ONLY: get_compdof_all_network
  USE mpi_utils,       ONLY: shr_mpi_bcast, shr_mpi_scatterV
  USE nr_utils,        ONLY: arth
  USE eccc_lake_hydro, ONLY: T_f
  USE thermal_state
  USE thermal_io,      ONLY: thermal_comm_outlet

  implicit none

  private
  public :: thermal_pio_new_file
  public :: thermal_pio_output
  public :: thermal_pio_init_hist
  public :: thermal_pio_close_all
  public :: thermal_restart_write
  public :: thermal_restart_read

  ! --- Module-private PIO state for thermal history/restart ---
  logical(lgt),      save :: decomp_ready       = .false.
  type(io_desc_t),   save :: ioDesc_prof_float
  type(io_desc_t),   save :: ioDesc_prof_double
  type(io_desc_t),   save :: ioDesc_qturb_double
  type(io_desc_t),   save :: ioDesc_ice_double
  type(io_desc_t),   save :: ioDesc_snow_double
  type(io_desc_t),   save :: ioDesc_route_double
  type(io_desc_t),   save :: ioDesc_rch_int_therm

  type(file_desc_t), save :: therm_hist_desc
  logical(lgt),      save :: therm_hist_open    = .false.
  integer(i4b),      save :: therm_hist_iTime   = 0
  character(len=FileStrLen), save :: therm_hfileout = ''

  ! --- Accumulation buffers for history averaging ---
  logical(lgt),      save :: buf_init           = .false.
  integer(i4b),      save :: nt_acc             = 0
  integer(i4b),      save :: nRch_loc_save      = 0
  integer(i4b), allocatable, save :: idx_write(:)
  real(dp),     allocatable, save :: acc_water_temp(:)
  real(dp),     allocatable, save :: acc_stream_qnet(:)
  real(dp),     allocatable, save :: acc_stream_swnet(:)
  real(dp),     allocatable, save :: acc_stream_lwnet(:)
  real(dp),     allocatable, save :: acc_stream_sh(:)
  real(dp),     allocatable, save :: acc_stream_lh(:)
  real(dp),     allocatable, save :: acc_lake_tsfc(:)
  real(dp),     allocatable, save :: acc_lake_hice(:)
  real(dp),     allocatable, save :: acc_lake_hsnow(:)
  real(dp),     allocatable, save :: acc_lake_evap(:)
  real(dp),     allocatable, save :: acc_lake_wse(:)
  real(dp),     allocatable, save :: acc_lake_prof(:,:)

CONTAINS

  ! --------------------------------------------------------------------------
  ! Utility: primary non-SUM routing method index
  ! --------------------------------------------------------------------------
  pure function primary_route_idx() result(idx_p)
    integer(i4b) :: idx_p, ix
    idx_p = 1
    do ix = 1, nRoutes
      if (routeMethods(ix) /= accumRunoff) then
        idx_p = ix
        exit
      end if
    end do
  end function primary_route_idx

  ! --------------------------------------------------------------------------
  ! Build thermal filename from main mizuRoute history/restart filename
  ! --------------------------------------------------------------------------
  subroutine derive_thermal_fname(src_name, tag_from, tag_to, dst_name)
    character(*), intent(in)  :: src_name, tag_from, tag_to
    character(*), intent(out) :: dst_name
    integer(i4b) :: pos

    pos = index(src_name, trim(tag_from), back=.true.)
    if (pos > 0) then
      dst_name = src_name(1:pos-1) // trim(tag_to) // src_name(pos+len_trim(tag_from):)
    else
      pos = index(src_name, '.nc', back=.true.)
      if (pos > 0) then
        dst_name = src_name(1:pos-1) // '.thermal.nc'
      else
        dst_name = trim(src_name) // '.thermal.nc'
      end if
    end if
  end subroutine derive_thermal_fname

  ! --------------------------------------------------------------------------
  ! Create PIO decompositions needed for 2D lake & multi-route thermal arrays
  ! --------------------------------------------------------------------------
  subroutine ensure_thermal_decomp(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    integer(i4b), allocatable :: compdof_rch(:), compdof_hru(:)
    integer(i4b) :: n_ice_dim, n_snow_dim

    ierr = 0
    message = 'ensure_thermal_decomp/'
    if (decomp_ready) return

    call get_compdof_all_network(compdof_rch, compdof_hru)

    call pio_decomp(pioSystem, ncd_int, [nRch], compdof_rch, ioDesc_rch_int_therm)
    call pio_decomp(pioSystem, ncd_double, [nRch, nRoutes], compdof_rch, ioDesc_route_double)

    if (max_water_layers > 0) then
      n_ice_dim  = 5
      n_snow_dim = 5
      call pio_decomp(pioSystem, ncd_float,  [nRch, max_water_layers],     compdof_rch, ioDesc_prof_float)
      call pio_decomp(pioSystem, ncd_double, [nRch, max_water_layers],     compdof_rch, ioDesc_prof_double)
      call pio_decomp(pioSystem, ncd_double, [nRch, max_water_layers + 1], compdof_rch, ioDesc_qturb_double)
      call pio_decomp(pioSystem, ncd_double, [nRch, n_ice_dim],            compdof_rch, ioDesc_ice_double)
      call pio_decomp(pioSystem, ncd_double, [nRch, n_snow_dim],           compdof_rch, ioDesc_snow_double)
    end if

    deallocate(compdof_rch, compdof_hru)
    decomp_ready = .true.
  end subroutine ensure_thermal_decomp

  ! --------------------------------------------------------------------------
  ! Initialize local index_write and accumulation buffers
  ! --------------------------------------------------------------------------
  subroutine ensure_acc_buffers(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    ierr = 0
    message = 'ensure_acc_buffers/'
    if (buf_init) return

    if (masterproc) then
      nRch_loc_save = sum(rch_per_proc(-1:pid))
      allocate(idx_write(max(nRch_loc_save, 1)))
      if (nRch_mainstem > 0) then
        idx_write(1:nRch_mainstem) = arth(1, 1, nRch_mainstem)
      end if
      if (rch_per_proc(0) > 0) then
        idx_write(nRch_mainstem+1:nRch_loc_save) = arth(nRch_mainstem+nTribOutlet+1, 1, rch_per_proc(0))
      end if
    else
      nRch_loc_save = rch_per_proc(pid)
      allocate(idx_write(max(nRch_loc_save, 1)))
      if (nRch_loc_save > 0) idx_write(1:nRch_loc_save) = arth(1, 1, nRch_loc_save)
    end if

    allocate(acc_water_temp(max(nRch_loc_save, 1)),  acc_stream_qnet(max(nRch_loc_save, 1)),  &
             acc_stream_swnet(max(nRch_loc_save, 1)),acc_stream_lwnet(max(nRch_loc_save, 1)), &
             acc_stream_sh(max(nRch_loc_save, 1)),   acc_stream_lh(max(nRch_loc_save, 1)),    &
             acc_lake_tsfc(max(nRch_loc_save, 1)),   acc_lake_hice(max(nRch_loc_save, 1)),    &
             acc_lake_hsnow(max(nRch_loc_save, 1)),  acc_lake_evap(max(nRch_loc_save, 1)),    &
             acc_lake_wse(max(nRch_loc_save, 1)),    source=0.0_dp, stat=ierr)
    if (ierr /= 0) then; message = trim(message) // 'allocation failure for 1D acc buffers'; return; end if

    if (max_water_layers > 0) then
      allocate(acc_lake_prof(max(nRch_loc_save, 1), max_water_layers), source=0.0_dp, stat=ierr)
      if (ierr /= 0) then; message = trim(message) // 'allocation failure for 2D acc buffer'; return; end if
    end if

    nt_acc   = 0
    buf_init = .true.
  end subroutine ensure_acc_buffers

  ! --------------------------------------------------------------------------
  ! Create a new thermal history NetCDF file when main_new_file creates one
  ! --------------------------------------------------------------------------
  subroutine thermal_pio_new_file(createNewFile, ierr, message)
    logical(lgt), intent(in)  :: createNewFile
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    character(len=strLen) :: cmessage

    ierr = 0
    message = 'thermal_pio_new_file/'
    if (.not. is_thermal_sim) return
    if (.not. createNewFile) return

    call ensure_thermal_decomp(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call thermal_pio_close_all()
    call derive_thermal_fname(hfileout, '.h.', '.thermal.h.', therm_hfileout)
    call create_thermal_hist_nc(therm_hfileout, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
  end subroutine thermal_pio_new_file

  subroutine create_thermal_hist_nc(fname, ierr, message)
    character(*), intent(in)  :: fname
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    integer(i4b)          :: dim_time, dim_tbound, dim_seg, dim_lev
    character(len=strLen) :: cmessage

    ierr = 0
    message = 'create_thermal_hist_nc/'

    call createFile(pioSystem, trim(fname), pio_typename, pio_netcdf_format, therm_hist_desc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call def_dim(therm_hist_desc, 'time', -999, dim_time)
    call def_dim(therm_hist_desc, 'tbound', 2, dim_tbound)
    call def_dim(therm_hist_desc, 'seg', nRch, dim_seg)
    if (max_water_layers > 0 .and. out_therm_lake_prof) then
      call def_dim(therm_hist_desc, 'lev', max_water_layers, dim_lev)
    end if

    call def_var(therm_hist_desc, 'time', ncd_double, ierr, cmessage, &
                 pioDimId=[dim_time], vdesc='time', vunit=time_units, vcal=calendar)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call def_var(therm_hist_desc, 'time_bounds', ncd_double, ierr, cmessage, &
                 pioDimId=[dim_tbound, dim_time], vdesc='time interval endpoints', vunit=time_units, vcal=calendar)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call def_var(therm_hist_desc, 'reachID', ncd_int, ierr, cmessage, &
                 pioDimId=[dim_seg], vdesc='reach ID', vunit='-')
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    if (out_therm_water_temp) then
      call def_var(therm_hist_desc, 'waterTemp', ncd_float, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_time], vdesc='water temperature at reach/lake outlet', vunit='degC')
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if

    if (out_therm_stream_flux) then
      call def_var(therm_hist_desc, 'surfaceQnet', ncd_float, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_time], vdesc='net surface heat flux', vunit='W/m2')
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      call def_var(therm_hist_desc, 'surfaceSWnet', ncd_float, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_time], vdesc='net absorbed shortwave flux', vunit='W/m2')
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      call def_var(therm_hist_desc, 'surfaceLWnet', ncd_float, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_time], vdesc='net longwave flux', vunit='W/m2')
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      call def_var(therm_hist_desc, 'surfaceSH', ncd_float, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_time], vdesc='sensible heat flux (downward positive)', vunit='W/m2')
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      call def_var(therm_hist_desc, 'surfaceLH', ncd_float, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_time], vdesc='latent heat flux (downward positive)', vunit='W/m2')
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if

    if (max_water_layers > 0) then
      if (out_therm_lake_sfc) then
        call def_var(therm_hist_desc, 'lakeSfcTemp', ncd_float, ierr, cmessage, &
                     pioDimId=[dim_seg, dim_time], vdesc='lake surface temperature (ice skin or top water)', vunit='degC')
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
        call def_var(therm_hist_desc, 'lakeWSE', ncd_float, ierr, cmessage, &
                     pioDimId=[dim_seg, dim_time], vdesc='lake water surface elevation anomaly', vunit='m')
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      end if

      if (out_therm_lake_ice) then
        call def_var(therm_hist_desc, 'lakeIceThick', ncd_float, ierr, cmessage, &
                     pioDimId=[dim_seg, dim_time], vdesc='lake ice thickness', vunit='m')
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
        call def_var(therm_hist_desc, 'lakeSnowDepth', ncd_float, ierr, cmessage, &
                     pioDimId=[dim_seg, dim_time], vdesc='lake snow depth', vunit='m')
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      end if

      if (out_therm_lake_flux) then
        call def_var(therm_hist_desc, 'lakeEvap', ncd_float, ierr, cmessage, &
                     pioDimId=[dim_seg, dim_time], vdesc='lake evaporation rate', vunit='m3/s')
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      end if

      if (out_therm_lake_prof) then
        call def_var(therm_hist_desc, 'lakeTempProfile', ncd_float, ierr, cmessage, &
                     pioDimId=[dim_seg, dim_lev, dim_time], vdesc='1D lake water temperature profile', vunit='degC')
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      end if
    end if

    call put_attr(therm_hist_desc, ncd_global, 'mizuRoute-version', version, ierr, cmessage)
    call put_attr(therm_hist_desc, ncd_global, 'gitBranch', gitBranch, ierr, cmessage)
    call put_attr(therm_hist_desc, ncd_global, 'gitHash', gitHash, ierr, cmessage)

    call end_def(therm_hist_desc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call write_netcdf(therm_hist_desc, 'reachID', reachID, [1], [nRch], ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    therm_hist_open  = .true.
    therm_hist_iTime = 0
  end subroutine create_thermal_hist_nc

  ! --------------------------------------------------------------------------
  ! Open existing thermal history file on continue_run
  ! --------------------------------------------------------------------------
  subroutine thermal_pio_init_hist(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    logical(lgt)          :: lexist
    character(len=strLen) :: cmessage

    ierr = 0
    message = 'thermal_pio_init_hist/'
    if (.not. is_thermal_sim) return

    call ensure_thermal_decomp(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call derive_thermal_fname(hfileout, '.h.', '.thermal.h.', therm_hfileout)
    inquire(file=trim(therm_hfileout), exist=lexist)
    if (lexist) then
      call openFile(pioSystem, therm_hist_desc, trim(therm_hfileout), pio_typename, &
                    ncd_write, therm_hist_open, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      call inq_dim_len(therm_hist_desc, 'time', therm_hist_iTime)
    else
      call create_thermal_hist_nc(therm_hfileout, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if
  end subroutine thermal_pio_init_hist

  ! --------------------------------------------------------------------------
  ! Accumulate and write thermal history variables synchronized with output()
  ! --------------------------------------------------------------------------
  subroutine thermal_pio_output(writeHistory, timeVar_hist, timeStampOffset, ierr, message)
    logical(lgt), intent(in)  :: writeHistory
    real(dp),     intent(in)  :: timeVar_hist(2)
    real(dp),     intent(in)  :: timeStampOffset
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    integer(i4b)          :: i, jSlot, k, idx_p, nw
    real(dp)              :: timeVar_write, inv_nt
    real(sp), allocatable :: arr1d(:), arr2d(:,:)
    character(len=strLen) :: cmessage

    ierr = 0
    message = 'thermal_pio_output/'
    if (.not. is_thermal_sim) return

    call ensure_thermal_decomp(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call ensure_acc_buffers(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    idx_p  = primary_route_idx()
    nt_acc = nt_acc + 1

    do i = 1, nRch_loc_save
      jSlot = idx_write(i)
      acc_water_temp(i)   = acc_water_temp(i)   + thermRch(jSlot)%water_temp(idx_p)
      acc_stream_qnet(i)  = acc_stream_qnet(i)  + thermRch(jSlot)%stream_qnet
      acc_stream_swnet(i) = acc_stream_swnet(i) + thermRch(jSlot)%stream_swnet
      acc_stream_lwnet(i) = acc_stream_lwnet(i) + thermRch(jSlot)%stream_lwnet
      acc_stream_sh(i)    = acc_stream_sh(i)    + thermRch(jSlot)%stream_sh
      acc_stream_lh(i)    = acc_stream_lh(i)    + thermRch(jSlot)%stream_lh

      if (thermRch(jSlot)%lake_active) then
        acc_lake_tsfc(i)  = acc_lake_tsfc(i)  + (thermRch(jSlot)%lst%T_sfc - T_f)
        acc_lake_hice(i)  = acc_lake_hice(i)  + thermRch(jSlot)%lst%h_ice
        acc_lake_hsnow(i) = acc_lake_hsnow(i) + thermRch(jSlot)%lst%h_snow
        acc_lake_evap(i)  = acc_lake_evap(i)  + thermRch(jSlot)%lst%evap_rate_ms * thermRch(jSlot)%lpar%A_int(1)
        acc_lake_wse(i)   = acc_lake_wse(i)   + thermRch(jSlot)%lst%WSE
        if (max_water_layers > 0) then
          nw = thermRch(jSlot)%lpar%n_water
          acc_lake_prof(i, 1:nw) = acc_lake_prof(i, 1:nw) + (thermRch(jSlot)%lst%T_water(1:nw) - T_f)
        end if
      end if
    end do

    if (.not. writeHistory) return

    if (.not. therm_hist_open) then
      call create_thermal_hist_nc(therm_hfileout, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if

    therm_hist_iTime = therm_hist_iTime + 1
    timeVar_write    = timeVar_hist(1) + timeStampOffset / sec2tunit

    call write_netcdf(therm_hist_desc, 'time', [timeVar_write], [therm_hist_iTime], [1], ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call write_netcdf(therm_hist_desc, 'time_bounds', timeVar_hist, [1, therm_hist_iTime], [2, 1], ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    inv_nt = 1.0_dp / real(max(nt_acc, 1), dp)
    allocate(arr1d(max(nRch_loc_save, 1)))

    if (out_therm_water_temp) then
      if (nRch_loc_save > 0) arr1d(1:nRch_loc_save) = real(acc_water_temp(1:nRch_loc_save) * inv_nt, sp)
      call write_pnetcdf_recdim(therm_hist_desc, 'waterTemp', arr1d, ioDesc_rch_float, therm_hist_iTime, ierr, cmessage)
      if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    end if

    if (out_therm_stream_flux) then
      call write_1d_avg('surfaceQnet',  acc_stream_qnet)
      call write_1d_avg('surfaceSWnet', acc_stream_swnet)
      call write_1d_avg('surfaceLWnet', acc_stream_lwnet)
      call write_1d_avg('surfaceSH',    acc_stream_sh)
      call write_1d_avg('surfaceLH',    acc_stream_lh)
      if (ierr /= 0) return
    end if

    if (max_water_layers > 0) then
      if (out_therm_lake_sfc) then
        call write_1d_lake_avg('lakeSfcTemp', acc_lake_tsfc)
        call write_1d_lake_avg('lakeWSE',     acc_lake_wse)
        if (ierr /= 0) return
      end if
      if (out_therm_lake_ice) then
        call write_1d_lake_avg('lakeIceThick',  acc_lake_hice)
        call write_1d_lake_avg('lakeSnowDepth', acc_lake_hsnow)
        if (ierr /= 0) return
      end if
      if (out_therm_lake_flux) then
        call write_1d_lake_avg('lakeEvap', acc_lake_evap)
        if (ierr /= 0) return
      end if
      if (out_therm_lake_prof) then
        allocate(arr2d(max(nRch_loc_save, 1), max_water_layers))
        arr2d = real(realMissing, sp)
        do i = 1, nRch_loc_save
          jSlot = idx_write(i)
          if (thermRch(jSlot)%lake_active) then
            nw = thermRch(jSlot)%lpar%n_water
            do k = 1, nw
              arr2d(i, k) = real(acc_lake_prof(i, k) * inv_nt, sp)
            end do
          end if
        end do
        call write_pnetcdf_recdim(therm_hist_desc, 'lakeTempProfile', arr2d, ioDesc_prof_float, therm_hist_iTime, ierr, cmessage)
        deallocate(arr2d)
        if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
      end if
    end if

    call sync_file(therm_hist_desc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    ! Reset accumulators
    nt_acc = 0
    acc_water_temp = 0.0_dp; acc_stream_qnet = 0.0_dp; acc_stream_swnet = 0.0_dp
    acc_stream_lwnet = 0.0_dp; acc_stream_sh = 0.0_dp; acc_stream_lh = 0.0_dp
    acc_lake_tsfc = 0.0_dp; acc_lake_hice = 0.0_dp; acc_lake_hsnow = 0.0_dp
    acc_lake_evap = 0.0_dp; acc_lake_wse = 0.0_dp
    if (allocated(acc_lake_prof)) acc_lake_prof = 0.0_dp

    deallocate(arr1d)

  contains
    subroutine write_1d_avg(vname, acc_buf)
      character(*), intent(in) :: vname
      real(dp),     intent(in) :: acc_buf(:)
      if (nRch_loc_save > 0) arr1d(1:nRch_loc_save) = real(acc_buf(1:nRch_loc_save) * inv_nt, sp)
      call write_pnetcdf_recdim(therm_hist_desc, trim(vname), arr1d, ioDesc_rch_float, therm_hist_iTime, ierr, cmessage)
      if (ierr /= 0) message = trim(message) // trim(cmessage)
    end subroutine write_1d_avg

    subroutine write_1d_lake_avg(vname, acc_buf)
      character(*), intent(in) :: vname
      real(dp),     intent(in) :: acc_buf(:)
      integer(i4b) :: ii
      do ii = 1, nRch_loc_save
        if (thermRch(idx_write(ii))%lake_active) then
          arr1d(ii) = real(acc_buf(ii) * inv_nt, sp)
        else
          arr1d(ii) = real(realMissing, sp)
        end if
      end do
      call write_pnetcdf_recdim(therm_hist_desc, trim(vname), arr1d, ioDesc_rch_float, therm_hist_iTime, ierr, cmessage)
      if (ierr /= 0) message = trim(message) // trim(cmessage)
    end subroutine write_1d_lake_avg
  end subroutine thermal_pio_output

  subroutine thermal_pio_close_all()
    if (therm_hist_open) then
      call closeFile(therm_hist_desc, therm_hist_open)
    end if
  end subroutine thermal_pio_close_all

  ! --------------------------------------------------------------------------
  ! Write thermal restart file <case_name>.thermal.r.<timestamp>.nc
  ! --------------------------------------------------------------------------
  subroutine thermal_restart_write(ierr, message)
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    character(len=FileStrLen) :: therm_rfile
    character(len=strLen)     :: cmessage
    type(file_desc_t)         :: rdesc
    logical(lgt)              :: ropen
    integer(i4b)              :: dim_seg, dim_rt, dim_lev, dim_levp1, dim_ice, dim_snow
    integer(i4b)              :: i, jSlot, nw
    real(dp),     allocatable :: d1(:), d2(:,:), dr(:,:)
    integer(i4b), allocatable :: i1(:)

    ierr = 0
    message = 'thermal_restart_write/'
    if (.not. is_thermal_sim) return

    call ensure_thermal_decomp(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if
    call ensure_acc_buffers(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call derive_thermal_fname(rfileout, '.r.', '.thermal.r.', therm_rfile)

    call createFile(pioSystem, trim(therm_rfile), pio_typename, pio_netcdf_format, rdesc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call def_dim(rdesc, 'seg',    nRch,    dim_seg)
    call def_dim(rdesc, 'nroute', nRoutes, dim_rt)

    call def_var(rdesc, 'reachID', ncd_int, ierr, cmessage, pioDimId=[dim_seg], vdesc='reach ID', vunit='-')
    call def_var(rdesc, 'stream_heat_mass',  ncd_double, ierr, cmessage, &
                 pioDimId=[dim_seg, dim_rt], vdesc='stream heat content', vunit='degC*m3')
    call def_var(rdesc, 'stream_heat_flux',  ncd_double, ierr, cmessage, &
                 pioDimId=[dim_seg, dim_rt], vdesc='stream outflow heat flux', vunit='degC*m3/s')
    call def_var(rdesc, 'stream_water_temp', ncd_double, ierr, cmessage, &
                 pioDimId=[dim_seg, dim_rt], vdesc='stream/lake outflow temperature', vunit='degC')

    if (max_water_layers > 0) then
      call def_dim(rdesc, 'lev',      max_water_layers,     dim_lev)
      call def_dim(rdesc, 'lev_int',  max_water_layers + 1, dim_levp1)
      call def_dim(rdesc, 'ice_lev',  5,                    dim_ice)
      call def_dim(rdesc, 'snow_lev', 5,                    dim_snow)

      call def_var(rdesc, 'lake_is_ice',      ncd_int,    ierr, cmessage, &
                   pioDimId=[dim_seg], vdesc='lake ice flag (1=ice, 0=open)', vunit='-')
      call def_var(rdesc, 'lake_h_ice',       ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg], vdesc='lake ice thickness', vunit='m')
      call def_var(rdesc, 'lake_h_snow',      ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg], vdesc='lake snow depth', vunit='m')
      call def_var(rdesc, 'lake_swe_snow',    ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg], vdesc='lake snow water equivalent', vunit='m')
      call def_var(rdesc, 'lake_rho_snow',    ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg], vdesc='lake snow density', vunit='kg/m3')
      call def_var(rdesc, 'lake_melt_energy', ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg], vdesc='lake surface melt energy', vunit='W/m2')
      call def_var(rdesc, 'lake_wse',         ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg], vdesc='lake water surface elevation anomaly', vunit='m')

      call def_var(rdesc, 'lake_T_water', ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_lev],   vdesc='lake water temp profile', vunit='K')
      call def_var(rdesc, 'lake_U_curr',  ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_lev],   vdesc='lake u velocity', vunit='m/s')
      call def_var(rdesc, 'lake_V_curr',  ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_lev],   vdesc='lake v velocity', vunit='m/s')
      call def_var(rdesc, 'lake_T_sed',   ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_lev],   vdesc='lake sediment temp', vunit='K')
      call def_var(rdesc, 'lake_q_turb',  ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_levp1], vdesc='lake turbulent velocity scale', vunit='m/s')
      call def_var(rdesc, 'lake_T_ice',   ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_ice],   vdesc='lake ice temp profile', vunit='K')
      call def_var(rdesc, 'lake_T_snow',  ncd_double, ierr, cmessage, &
                   pioDimId=[dim_seg, dim_snow],  vdesc='lake snow temp profile', vunit='K')
    end if

    call end_def(rdesc, ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    call write_netcdf(rdesc, 'reachID', reachID, [1], [nRch], ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

    allocate(dr(max(nRch_loc_save, 1), nRoutes))
    do i = 1, nRch_loc_save
      jSlot = idx_write(i)
      dr(i, :) = thermRch(jSlot)%heat_mass(1, :)
    end do
    call write_pnetcdf(rdesc, 'stream_heat_mass', dr, ioDesc_route_double, ierr, cmessage)

    do i = 1, nRch_loc_save
      jSlot = idx_write(i)
      dr(i, :) = thermRch(jSlot)%heat_flux(:)
    end do
    call write_pnetcdf(rdesc, 'stream_heat_flux', dr, ioDesc_route_double, ierr, cmessage)

    do i = 1, nRch_loc_save
      jSlot = idx_write(i)
      dr(i, :) = thermRch(jSlot)%water_temp(:)
    end do
    call write_pnetcdf(rdesc, 'stream_water_temp', dr, ioDesc_route_double, ierr, cmessage)
    deallocate(dr)

    if (max_water_layers > 0) then
      allocate(i1(max(nRch_loc_save, 1)), d1(max(nRch_loc_save, 1)))
      i1 = 0; d1 = 0.0_dp
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) then
          if (thermRch(jSlot)%lst%is_ice_covered) i1(i) = 1
          d1(i) = thermRch(jSlot)%lst%h_ice
        end if
      end do
      call write_pnetcdf(rdesc, 'lake_is_ice', i1, ioDesc_rch_int_therm, ierr, cmessage)
      call write_pnetcdf(rdesc, 'lake_h_ice',  d1, ioDesc_rch_double,    ierr, cmessage)

      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        d1(i) = merge(thermRch(jSlot)%lst%h_snow, 0.0_dp, thermRch(jSlot)%lake_active)
      end do
      call write_pnetcdf(rdesc, 'lake_h_snow', d1, ioDesc_rch_double, ierr, cmessage)

      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        d1(i) = merge(thermRch(jSlot)%lst%SWE_snow, 0.0_dp, thermRch(jSlot)%lake_active)
      end do
      call write_pnetcdf(rdesc, 'lake_swe_snow', d1, ioDesc_rch_double, ierr, cmessage)

      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        d1(i) = merge(thermRch(jSlot)%lst%rho_snow, 250.0_dp, thermRch(jSlot)%lake_active)
      end do
      call write_pnetcdf(rdesc, 'lake_rho_snow', d1, ioDesc_rch_double, ierr, cmessage)

      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        d1(i) = merge(thermRch(jSlot)%lst%MeltEnergy, 0.0_dp, thermRch(jSlot)%lake_active)
      end do
      call write_pnetcdf(rdesc, 'lake_melt_energy', d1, ioDesc_rch_double, ierr, cmessage)

      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        d1(i) = merge(thermRch(jSlot)%lst%WSE, 0.0_dp, thermRch(jSlot)%lake_active)
      end do
      call write_pnetcdf(rdesc, 'lake_wse', d1, ioDesc_rch_double, ierr, cmessage)
      deallocate(i1, d1)

      allocate(d2(max(nRch_loc_save, 1), max_water_layers))
      d2 = 0.0_dp
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) then
          nw = thermRch(jSlot)%lpar%n_water
          d2(i, 1:nw) = thermRch(jSlot)%lst%T_water(1:nw)
        end if
      end do
      call write_pnetcdf(rdesc, 'lake_T_water', d2, ioDesc_prof_double, ierr, cmessage)

      d2 = 0.0_dp
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) then
          nw = thermRch(jSlot)%lpar%n_water
          d2(i, 1:nw) = thermRch(jSlot)%lst%U_curr(1:nw)
        end if
      end do
      call write_pnetcdf(rdesc, 'lake_U_curr', d2, ioDesc_prof_double, ierr, cmessage)

      d2 = 0.0_dp
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) then
          nw = thermRch(jSlot)%lpar%n_water
          d2(i, 1:nw) = thermRch(jSlot)%lst%V_curr(1:nw)
        end if
      end do
      call write_pnetcdf(rdesc, 'lake_V_curr', d2, ioDesc_prof_double, ierr, cmessage)

      d2 = 0.0_dp
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) then
          nw = thermRch(jSlot)%lpar%n_water
          d2(i, 1:nw) = thermRch(jSlot)%lst%T_sed(1, 1:nw)
        end if
      end do
      call write_pnetcdf(rdesc, 'lake_T_sed', d2, ioDesc_prof_double, ierr, cmessage)
      deallocate(d2)

      allocate(d2(max(nRch_loc_save, 1), max_water_layers + 1))
      d2 = 0.0_dp
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) then
          nw = thermRch(jSlot)%lpar%n_water
          d2(i, 1:nw+1) = thermRch(jSlot)%lst%q_turb(1:nw+1)
        end if
      end do
      call write_pnetcdf(rdesc, 'lake_q_turb', d2, ioDesc_qturb_double, ierr, cmessage)
      deallocate(d2)

      allocate(d2(max(nRch_loc_save, 1), 5))
      d2 = T_f
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) d2(i, 1:5) = thermRch(jSlot)%lst%T_ice(1:5)
      end do
      call write_pnetcdf(rdesc, 'lake_T_ice', d2, ioDesc_ice_double, ierr, cmessage)

      d2 = T_f
      do i = 1, nRch_loc_save
        jSlot = idx_write(i)
        if (thermRch(jSlot)%lake_active) d2(i, 1:5) = thermRch(jSlot)%lst%T_snow(1:5)
      end do
      call write_pnetcdf(rdesc, 'lake_T_snow', d2, ioDesc_snow_double, ierr, cmessage)
      deallocate(d2)
    end if

    ropen = .true.
    call closeFile(rdesc, ropen)
  end subroutine thermal_restart_write

  ! --------------------------------------------------------------------------
  ! Read thermal restart file on masterproc and scatter to all MPI ranks
  ! --------------------------------------------------------------------------
  subroutine thermal_restart_read(fname_main_state, ierr, message)
    character(*), intent(in)  :: fname_main_state
    integer(i4b), intent(out) :: ierr
    character(*), intent(out) :: message

    character(len=FileStrLen) :: therm_rfile
    character(len=strLen)     :: cmessage
    logical(lgt)              :: lexist
    integer(i4b)              :: ncid, varid, ix, k, iSlot, nw
    real(dp),     allocatable :: g2d(:,:), l1d(:), g1d(:)
    integer(i4b), allocatable :: gi1d(:), li1d(:)

    ierr = 0
    message = 'thermal_restart_read/'
    if (.not. is_thermal_sim) return

    if (trim(fname_therm_state_in) /= trim(charMissing)) then
      if (fname_therm_state_in(1:1) == '/' .or. fname_therm_state_in(1:1) == '\' .or. &
          (len_trim(fname_therm_state_in) >= 2 .and. fname_therm_state_in(2:2) == ':')) then
        therm_rfile = trim(fname_therm_state_in)
      else
        therm_rfile = trim(restart_dir) // trim(fname_therm_state_in)
      end if
      inquire(file=trim(therm_rfile), exist=lexist)
      if (.not. lexist) then
        ierr = 20
        message = trim(message) // 'thermal restart file not found: ' // trim(therm_rfile)
        return
      end if
    else
      call derive_thermal_fname(fname_main_state, '.r.', '.thermal.r.', therm_rfile)
      inquire(file=trim(therm_rfile), exist=lexist)
      if (.not. lexist) then
        if (masterproc) then
          write(iulog, '(2A)') 'WARNING: thermal restart file not found, using cold-start thermal states: ', trim(therm_rfile)
        end if
        return
      end if
    end if

    if (masterproc) then
      ierr = nf90_open(trim(therm_rfile), nf90_nowrite, ncid)
      if (ierr /= 0) then; message = trim(message) // trim(nf90_strerror(ierr)); end if
    end if
    call shr_mpi_bcast(ierr, cmessage)
    if (ierr /= 0) return

    ! 1. Stream heat_mass, heat_flux, water_temp (nRch, nRoutes)
    allocate(g1d(nRch))
    call scatter_restart_2d_cols('stream_heat_mass', nRoutes, 1)
    call scatter_restart_2d_cols('stream_heat_flux', nRoutes, 2)
    call scatter_restart_2d_cols('stream_water_temp', nRoutes, 3)

    ! 2. Lake scalar & profile states
    if (max_water_layers > 0) then
      allocate(gi1d(nRch))
      if (masterproc) call get_nc_1d_int('lake_is_ice', gi1d)
      call shr_mpi_scatterV(gi1d(nRch_mainstem+1:nRch), rch_per_proc(0:nNodes-1), li1d, ierr, cmessage)
      if (masterproc .and. nRch_mainstem > 0) then
        do ix = 1, nRch_mainstem
          iSlot = thermal_slot(.true., ix)
          if (thermRch(iSlot)%lake_active) thermRch(iSlot)%lst%is_ice_covered = (gi1d(ix) == 1)
        end do
      end if
      do ix = 1, nRch_trib
        iSlot = thermal_slot(.false., ix)
        if (thermRch(iSlot)%lake_active) thermRch(iSlot)%lst%is_ice_covered = (li1d(ix) == 1)
      end do
      deallocate(gi1d)
      if (allocated(li1d)) deallocate(li1d)

      call scatter_restart_lake_1d('lake_h_ice',       1)
      call scatter_restart_lake_1d('lake_h_snow',      2)
      call scatter_restart_lake_1d('lake_swe_snow',    3)
      call scatter_restart_lake_1d('lake_rho_snow',    4)
      call scatter_restart_lake_1d('lake_melt_energy', 5)
      call scatter_restart_lake_1d('lake_wse',         6)

      call scatter_restart_lake_2d('lake_T_water', max_water_layers,     1)
      call scatter_restart_lake_2d('lake_U_curr',  max_water_layers,     2)
      call scatter_restart_lake_2d('lake_V_curr',  max_water_layers,     3)
      call scatter_restart_lake_2d('lake_T_sed',   max_water_layers,     4)
      call scatter_restart_lake_2d('lake_q_turb',  max_water_layers + 1, 5)
      call scatter_restart_lake_2d('lake_T_ice',   5,                    6)
      call scatter_restart_lake_2d('lake_T_snow',  5,                    7)

      ! Rebuild ice/snow grids from restored h_ice and h_snow
      if (masterproc .and. nRch_mainstem > 0) then
        do ix = 1, nRch_mainstem
          iSlot = thermal_slot(.true., ix)
          if (thermRch(iSlot)%lake_active) call rebuild_lake_ice_grid(thermRch(iSlot))
        end do
      end if
      do ix = 1, nRch_trib
        iSlot = thermal_slot(.false., ix)
        if (thermRch(iSlot)%lake_active) call rebuild_lake_ice_grid(thermRch(iSlot))
      end do
    end if

    deallocate(g1d)
    if (masterproc) ix = nf90_close(ncid)

    call thermal_comm_outlet(ierr, cmessage)
    if (ierr /= 0) then; message = trim(message) // trim(cmessage); return; end if

  contains

    subroutine get_nc_1d_int(vname, arr)
      character(*), intent(in)  :: vname
      integer(i4b), intent(out) :: arr(:)
      ierr = nf90_inq_varid(ncid, trim(vname), varid)
      if (ierr == 0) ierr = nf90_get_var(ncid, varid, arr)
    end subroutine get_nc_1d_int

    subroutine get_nc_1d_dp(vname, arr)
      character(*), intent(in)  :: vname
      real(dp),     intent(out) :: arr(:)
      ierr = nf90_inq_varid(ncid, trim(vname), varid)
      if (ierr == 0) ierr = nf90_get_var(ncid, varid, arr)
    end subroutine get_nc_1d_dp

    subroutine scatter_restart_2d_cols(vname, ncols, field_id)
      character(*), intent(in) :: vname
      integer(i4b), intent(in) :: ncols, field_id
      allocate(g2d(nRch, ncols))
      if (masterproc) then
        ierr = nf90_inq_varid(ncid, trim(vname), varid)
        if (ierr == 0) ierr = nf90_get_var(ncid, varid, g2d)
      end if
      do k = 1, ncols
        if (masterproc) g1d = g2d(:, k)
        call shr_mpi_scatterV(g1d(nRch_mainstem+1:nRch), rch_per_proc(0:nNodes-1), l1d, ierr, cmessage)
        if (masterproc .and. nRch_mainstem > 0) then
          do ix = 1, nRch_mainstem
            iSlot = thermal_slot(.true., ix)
            if (field_id == 1) thermRch(iSlot)%heat_mass(1, k) = g1d(ix)
            if (field_id == 2) thermRch(iSlot)%heat_flux(k)    = g1d(ix)
            if (field_id == 3) thermRch(iSlot)%water_temp(k)   = g1d(ix)
          end do
        end if
        do ix = 1, nRch_trib
          iSlot = thermal_slot(.false., ix)
          if (field_id == 1) thermRch(iSlot)%heat_mass(1, k) = l1d(ix)
          if (field_id == 2) thermRch(iSlot)%heat_flux(k)    = l1d(ix)
          if (field_id == 3) thermRch(iSlot)%water_temp(k)   = l1d(ix)
        end do
        if (allocated(l1d)) deallocate(l1d)
      end do
      deallocate(g2d)
    end subroutine scatter_restart_2d_cols

    subroutine scatter_restart_lake_1d(vname, field_id)
      character(*), intent(in) :: vname
      integer(i4b), intent(in) :: field_id
      if (masterproc) call get_nc_1d_dp(vname, g1d)
      call shr_mpi_scatterV(g1d(nRch_mainstem+1:nRch), rch_per_proc(0:nNodes-1), l1d, ierr, cmessage)
      if (masterproc .and. nRch_mainstem > 0) then
        do ix = 1, nRch_mainstem
          iSlot = thermal_slot(.true., ix)
          if (.not. thermRch(iSlot)%lake_active) cycle
          call assign_lake_scalar(thermRch(iSlot), field_id, g1d(ix))
        end do
      end if
      do ix = 1, nRch_trib
        iSlot = thermal_slot(.false., ix)
        if (.not. thermRch(iSlot)%lake_active) cycle
        call assign_lake_scalar(thermRch(iSlot), field_id, l1d(ix))
      end do
      if (allocated(l1d)) deallocate(l1d)
    end subroutine scatter_restart_lake_1d

    subroutine scatter_restart_lake_2d(vname, ncols, field_id)
      character(*), intent(in) :: vname
      integer(i4b), intent(in) :: ncols, field_id
      allocate(g2d(nRch, ncols))
      if (masterproc) then
        ierr = nf90_inq_varid(ncid, trim(vname), varid)
        if (ierr == 0) ierr = nf90_get_var(ncid, varid, g2d)
      end if
      do k = 1, ncols
        if (masterproc) g1d = g2d(:, k)
        call shr_mpi_scatterV(g1d(nRch_mainstem+1:nRch), rch_per_proc(0:nNodes-1), l1d, ierr, cmessage)
        if (masterproc .and. nRch_mainstem > 0) then
          do ix = 1, nRch_mainstem
            iSlot = thermal_slot(.true., ix)
            if (.not. thermRch(iSlot)%lake_active) cycle
            call assign_lake_col(thermRch(iSlot), field_id, k, g1d(ix))
          end do
        end if
        do ix = 1, nRch_trib
          iSlot = thermal_slot(.false., ix)
          if (.not. thermRch(iSlot)%lake_active) cycle
          call assign_lake_col(thermRch(iSlot), field_id, k, l1d(ix))
        end do
        if (allocated(l1d)) deallocate(l1d)
      end do
      deallocate(g2d)
    end subroutine scatter_restart_lake_2d

    subroutine assign_lake_scalar(slot, field_id, val)
      type(therm_rch_type), intent(inout) :: slot
      integer(i4b),         intent(in)    :: field_id
      real(dp),             intent(in)    :: val
      select case (field_id)
        case (1); slot%lst%h_ice      = val
        case (2); slot%lst%h_snow     = val
        case (3); slot%lst%SWE_snow   = val
        case (4); slot%lst%rho_snow   = val
        case (5); slot%lst%MeltEnergy = val
        case (6); slot%lst%WSE        = val
      end select
    end subroutine assign_lake_scalar

    subroutine assign_lake_col(slot, field_id, col, val)
      type(therm_rch_type), intent(inout) :: slot
      integer(i4b),         intent(in)    :: field_id, col
      real(dp),             intent(in)    :: val
      nw = slot%lpar%n_water
      select case (field_id)
        case (1); if (col <= nw)   slot%lst%T_water(col)  = val
        case (2); if (col <= nw)   slot%lst%U_curr(col)   = val
        case (3); if (col <= nw)   slot%lst%V_curr(col)   = val
        case (4); if (col <= nw)   slot%lst%T_sed(:, col) = val
        case (5); if (col <= nw+1) slot%lst%q_turb(col)   = val
        case (6); if (col <= 5)    slot%lst%T_ice(col)    = val
        case (7); if (col <= 5)    slot%lst%T_snow(col)   = val
      end select
    end subroutine assign_lake_col

    subroutine rebuild_lake_ice_grid(slot)
      type(therm_rch_type), intent(inout) :: slot
      integer(i4b) :: ii
      real(dp)     :: dx
      if (slot%lst%is_ice_covered .and. slot%lst%h_ice > 0.0_dp) then
        dx = slot%lst%h_ice / real(slot%lpar%n_ice, dp)
        do ii = 1, slot%lpar%n_ice + 1
          slot%lst%grid_z_ice(ii) = real(ii - 1, dp) * dx
        end do
        slot%lst%T_sfc = slot%lst%T_ice(1)
      else
        slot%lst%grid_z_ice = 0.0_dp
        slot%lst%T_sfc      = slot%lst%T_water(1)
      end if
      if (slot%lst%h_snow > 0.0_dp) then
        dx = slot%lst%h_snow / real(slot%lpar%n_snow, dp)
        do ii = 1, slot%lpar%n_snow + 1
          slot%lst%grid_z_snow(ii) = real(ii - 1, dp) * dx
        end do
        if (slot%lst%is_ice_covered) slot%lst%T_sfc = slot%lst%T_snow(1)
      else
        slot%lst%grid_z_snow = 0.0_dp
      end if
    end subroutine rebuild_lake_ice_grid
  end subroutine thermal_restart_read

END MODULE thermal_pio
