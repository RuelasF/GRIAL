module checkpoint_mpi
  use iso_c_binding, only: c_char, c_int, c_null_char
  use iso_fortran_env, only: error_unit, int32, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi_f08, only: MPI_Allreduce, MPI_Bcast, MPI_Gather, MPI_INTEGER, MPI_INTEGER8, MPI_LOGICAL, &
                     MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD
  use variables, n_steps_global => n_steps, integration_time_global => integration_time
  implicit none
  private
  public :: save_mpi_checkpoint, load_mpi_checkpoint, ensure_output_directory

  character(len=*), parameter :: block_magic = 'GRIAL_MPI_BLOCK_V1'
  character(len=*), parameter :: legacy_manifest_magic = 'GRIAL_MPI_CHECKPOINT_V1'
  character(len=*), parameter :: manifest_magic = 'GRIAL_MPI_CHECKPOINT_V2'

  interface
    integer(c_int) function posix_mkdir(path, mode) bind(C, name='mkdir')
      import c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int), value :: mode
    end function posix_mkdir

    integer(c_int) function posix_rename(old_path, new_path) bind(C, name='rename')
      import c_char, c_int
      character(kind=c_char), intent(in) :: old_path(*), new_path(*)
    end function posix_rename
  end interface

contains

  subroutine save_mpi_checkpoint(rank, ranks, blocks, dt_cfl, status)
    integer, intent(in) :: rank, ranks, blocks(3)
    real*8, intent(in) :: dt_cfl
    integer, intent(out) :: status
    character(len=32) :: generation, block_name
    character(len=:), allocatable :: directory, path
    integer :: header_size, unit_file, close_status
    integer(int32) :: block_header(10)
    integer(int64) :: signature(2), expected_size
    integer(int64), allocatable :: rank_signatures(:,:)
    real*8 :: saved_dt_cfl

    write(generation, '("checkpoint_step_",I0.9)') n_steps_global
    directory = trim(output_folder)//'/'//trim(generation)
    status = 0
    if (rank == 0) then
      call ensure_output_directory(trim(output_folder), status)
      if (status == 0) status = posix_mkdir(directory//c_null_char, int(o'777', c_int))
      if (status /= 0) write(error_unit,'(A,1X,A)') 'MPI checkpoint: no se pudo crear', directory
    end if
    call MPI_Bcast(status, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    if (status /= 0) return

    write(block_name, '("rank_",I0,".bin")') rank
    path = directory//'/'//trim(block_name)
    block_header = int([rank, n_steps_global, x_cell_offset, y_cell_offset, z_cell_offset, nx, ny, nz, neq, 8], int32)
    inquire(iolength=header_size) block_magic, block_header
    expected_size = int(header_size,int64) + 16_int64*size(up,kind=int64)
    open(newunit=unit_file, file=path, status='new', access='stream', form='unformatted', &
         action='write', iostat=status)
    if (status == 0) then
      write(unit_file, iostat=status) block_magic, block_header, up, p(1:nx,1:ny,1:nz,:)
      close(unit_file, iostat=close_status)
      if (status == 0) status = close_status
    end if
    if (status == 0) call checkpoint_file_signature(path, expected_size, signature, status)
    if (status /= 0) then
      signature = [-1_int64, 0_int64]
      write(error_unit,'(A,1X,I0,1X,A,1X,I0)') 'MPI checkpoint I/O rank', rank, path, status
    end if
    allocate(rank_signatures(2,merge(ranks,1,rank==0)))
    call MPI_Gather(signature, 2, MPI_INTEGER8, rank_signatures, 2, MPI_INTEGER8, 0, MPI_COMM_WORLD)

    if (rank == 0) then
      if (any(rank_signatures(1,:) < 0_int64)) then
        status = 1
      else
        saved_dt_cfl = dt_cfl
        call checkpoint_manifest(directory, blocks, saved_dt_cfl, rank_signatures, status, reading=.false.)
      end if
      if (status == 0) then
        write(*,'(A,1X,I0,1X,ES25.17E3,1X,A)') 'MPI checkpoint', n_steps_global, integration_time_global, directory
      else
        write(error_unit,'(A,1X,A)') 'MPI checkpoint incompleto:', directory
      end if
    end if
    call MPI_Bcast(status, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
  end subroutine save_mpi_checkpoint

  subroutine ensure_output_directory(path, status)
    character(len=*), intent(in) :: path
    integer, intent(out) :: status
    integer :: i
    logical :: exists

    status = 0
    do i = 2, len(path)
      if (path(i:i) /= '/') cycle
      status = posix_mkdir(path(:i-1)//c_null_char, int(o'777', c_int))
      if (status /= 0) then
        inquire(file=path(:i-1)//'/.', exist=exists)
        if (.not. exists) return
      end if
    end do
    status = posix_mkdir(path//c_null_char, int(o'777', c_int))
    if (status /= 0) then
      inquire(file=path//'/.', exist=exists)
      if (exists) status = 0
    end if
  end subroutine ensure_output_directory

  subroutine checkpoint_file_signature(path, expected_size, signature, status)
    character(len=*), intent(in) :: path
    integer(int64), intent(in) :: expected_size
    integer(int64), intent(out) :: signature(2)
    integer, intent(out) :: status
    integer :: unit_file, close_status, i, bit, index, count
    integer(int64) :: remaining, table(0:255), crc
    character(len=65536) :: bytes

    ! CRC-64/ECMA-182 de los bytes del archivo, con lectura acotada.
    do i = 0, 255
      crc = shiftl(int(i,int64),56)
      do bit = 1, 8
        if (btest(crc,63)) then
          crc = ieor(shiftl(crc,1),int(z'42F0E1EBA9EA3693',int64))
        else
          crc = shiftl(crc,1)
        end if
      end do
      table(i) = crc
    end do
    open(newunit=unit_file, file=path, status='old', access='stream', form='unformatted', &
         action='read', iostat=status)
    if (status /= 0) return
    inquire(unit=unit_file, size=remaining, iostat=status)
    crc = 0_int64
    if (status == 0) then
      if (remaining /= expected_size) status = 1
      do while (status == 0 .and. remaining > 0_int64)
        count = int(min(remaining,int(len(bytes),int64)))
        read(unit_file, iostat=status) bytes(:count)
        if (status /= 0) exit
        do i = 1, count
          index = int(ieor(shiftr(crc,56),int(iachar(bytes(i:i)),int64)))
          crc = ieor(shiftl(crc,8),table(index))
        end do
        remaining = remaining-count
      end do
    end if
    close(unit_file, iostat=close_status)
    if (status == 0) status = close_status
    if (status == 0) signature = [expected_size, crc]
  end subroutine checkpoint_file_signature

  subroutine load_mpi_checkpoint(directory, rank, ranks, blocks, dt_cfl, status)
    character(len=*), intent(in) :: directory
    integer, intent(in) :: rank, ranks, blocks(3)
    real*8, intent(out) :: dt_cfl
    integer, intent(out) :: status
    character(len=32) :: block_name
    character(len=len(block_magic)) :: magic
    character(len=:), allocatable :: path
    integer :: local_status, unit_file, close_status, header_size
    integer(int32) :: block_header(10), expected_header(10)
    integer(int64) :: expected_size, signature(2), rank_signatures(2,ranks)

    if (rank == 0) then
      call checkpoint_manifest(directory, blocks, dt_cfl, rank_signatures, status, reading=.true.)
      if (status /= 0) write(error_unit,'(A,1X,A)') 'MPI restart: manifiesto ausente o incompatible:', directory
    end if
    call MPI_Bcast(status, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    if (status /= 0) return
    call MPI_Bcast(n_steps_global, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast(integration_time_global, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD)
    call MPI_Bcast(dt_cfl, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD)
    call MPI_Bcast(perturbation_applied, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast(rank_signatures, size(rank_signatures), MPI_INTEGER8, 0, MPI_COMM_WORLD)

    write(block_name, '("rank_",I0,".bin")') rank
    path = directory//'/'//trim(block_name)
    expected_header = int([rank, n_steps_global, x_cell_offset, y_cell_offset, z_cell_offset, nx, ny, nz, neq, 8], int32)
    inquire(iolength=header_size) magic, block_header
    expected_size = int(header_size,int64) + 16_int64*size(up,kind=int64)
    call checkpoint_file_signature(path, expected_size, signature, local_status)
    if (local_status == 0) then
      if (any(signature /= rank_signatures(:,rank+1))) local_status = 1
    end if
    if (local_status == 0) then
      open(newunit=unit_file, file=path, status='old', access='stream', form='unformatted', &
           action='read', iostat=local_status)
      if (local_status == 0) then
        read(unit_file, iostat=local_status) magic, block_header
        if (local_status == 0) then
          if (magic /= block_magic .or. any(block_header /= expected_header)) local_status = 1
        end if
        if (local_status == 0) read(unit_file, iostat=local_status) up, p(1:nx,1:ny,1:nz,:)
        close(unit_file, iostat=close_status)
        if (local_status == 0) local_status = close_status
      end if
    end if
    if (local_status == 0) then
      if (.not. all(ieee_is_finite(up)) .or. .not. all(ieee_is_finite(p(1:nx,1:ny,1:nz,:)))) local_status = 1
    end if
    if (local_status /= 0) then
      write(error_unit,'(A,1X,I0,1X,A)') 'MPI restart: bloque ausente, corrupto o incompatible en rango', rank, path
    end if
    call MPI_Allreduce(merge(1,0,local_status /= 0), status, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD)
  end subroutine load_mpi_checkpoint

  subroutine checkpoint_manifest(directory, blocks, dt_cfl, rank_signatures, status, reading)
    character(len=*), intent(in) :: directory
    integer, intent(in) :: blocks(3)
    real*8, intent(inout) :: dt_cfl
    integer(int64), intent(inout) :: rank_signatures(:,:)
    integer, intent(out) :: status
    logical, intent(in) :: reading
    integer :: unit_file, close_status, global_shape(3), process_shape(3), n_steps, compare_status
    real*8 :: saved_dt_cfl, integration_time
    integer :: event_applied
    logical :: restored_event
    integer(int64) :: block_bytes(size(rank_signatures,2)), block_crc64(size(rank_signatures,2))
    character(len=len(manifest_magic)) :: magic
    character(len=512), allocatable :: expected(:), parsed(:)
    namelist /checkpoint/ global_shape, process_shape, n_steps, integration_time, saved_dt_cfl, &
                          block_bytes, block_crc64, nghost, case_id, metric_type, geom_type, &
                          r_min, r_max, y_min, y_max, z_min, z_max, use_log_r, r_shift, bh_mass, a_spin, &
                          adb_idx, CFL, final_time, checkpoint_interval, rec_method_id, riemann_solver_id, &
                          tvd_limiter_id, use_shock_sensor, shock_sensor_thresholds, &
                          sod_interface, sod_rho_left, sod_rho_right, sod_pressure_left, sod_pressure_right, &
                          strong_interface, strong_rho_left, strong_rho_right, strong_pressure_left, strong_pressure_right, &
                          shu_interface, shu_rho_left, shu_pressure_left, shu_rho_right, shu_rho_amplitude, &
                          shu_wave_number, shu_pressure_right, khi_half_width, khi_rho_inner, khi_rho_outer, &
                          khi_vx_inner, khi_vx_outer, khi_pressure, khi_perturbation_amplitude, &
                          khi_perturbation_wave_number, khi_perturbation_width, jet_ambient_density, &
                          jet_ambient_pressure, jet_ambient_velocity, jet_nozzle_radius, jet_nozzle_length, &
                          jet_density, jet_pressure, jet_velocity, advected_wave_density, advected_wave_amplitude, &
                          advected_wave_speed, advected_wave_pressure, advected_wave_number, &
                          michel_critical_radius, michel_critical_density, dust_accretion_constant, &
                          offaxis_radial_center, offaxis_phi_center, offaxis_width, offaxis_background_density, &
                          offaxis_background_pressure, offaxis_density_amplitude, offaxis_pressure_amplitude, &
                          fd_inner_radius, fd_pressure_max_radius, fd_polytropic_constant, &
                          fm_inner_radius, fm_pressure_max_radius, fm_polytropic_constant, &
                          do_ppi_diagnostics, diagnostic_stride, apply_perturbation, perturbation_type, &
                          perturbation_time, perturbation_amplitude, perturbation_mode, perturbation_seed, event_applied

    global_shape = [nx,ny,nz]*blocks
    process_shape = blocks
    if (.not. reading) then
      n_steps = n_steps_global
      integration_time = integration_time_global
      saved_dt_cfl = dt_cfl
      event_applied = merge(1,0,perturbation_applied)
      block_bytes = rank_signatures(1,:)
      block_crc64 = rank_signatures(2,:)
      open(newunit=unit_file, file=directory//'/manifest.tmp', status='new', action='write', iostat=status)
      if (status /= 0) return
      write(unit_file,'(A)',iostat=status) manifest_magic
      if (status == 0) write(unit_file,nml=checkpoint,iostat=status)
      close(unit_file,iostat=close_status)
      if (status == 0) status = close_status
      if (status == 0) status = posix_rename(directory//'/manifest.tmp'//c_null_char, directory//'/manifest'//c_null_char)
      return
    end if

    ! Los metadatos de evolución se validan aparte y la lectura no cambia el .par efectivo.
    n_steps = -1
    integration_time = -1.0d0
    saved_dt_cfl = -1.0d0
    event_applied = -1
    restored_event = .false.
    global_shape = -1
    process_shape = -1
    block_bytes = -1_int64
    block_crc64 = 0_int64
    allocate(expected(128+size(rank_signatures,2)), parsed(128+size(rank_signatures,2)))
    expected = ""
    parsed = ""
    write(expected,nml=checkpoint,iostat=status)
    if (status /= 0) return
    open(newunit=unit_file, file=directory//'/manifest', status='old', action='read', iostat=status)
    if (status /= 0) return
    magic = ''
    read(unit_file,'(A)',iostat=status) magic
    if (status == 0) then
      select case(magic)
      case(legacy_manifest_magic)
        ! V1 se escribió únicamente para evoluciones sin perturbación.
        if (apply_perturbation) status = 1
      case(manifest_magic)
      case default
        status = 1
      end select
    end if
    if (status == 0) read(unit_file,nml=checkpoint,iostat=status)
    if (status == 0 .and. magic == manifest_magic) then
      if (event_applied /= 0 .and. event_applied /= 1) status = 1
      restored_event = event_applied == 1
    end if
    close(unit_file,iostat=close_status)
    if (status == 0) status = close_status
    if (status == 0) then
      if (any(global_shape /= [nx,ny,nz]*blocks) .or. any(process_shape /= blocks) .or. &
          n_steps <= 0 .or. any(block_bytes <= 0_int64) .or. &
          .not. all(ieee_is_finite([integration_time,saved_dt_cfl]))) status = 1
    end if
    if (status == 0) then
      if (integration_time <= 0.0d0 .or. saved_dt_cfl <= 0.0d0) status = 1
      if (restored_event) then
        if (.not. apply_perturbation .or. integration_time <= perturbation_time) status = 1
      else if (apply_perturbation) then
        ! La inyección se atiende al iniciar el paso siguiente al cruce.
        if (integration_time > perturbation_time + saved_dt_cfl) status = 1
      end if
    end if
    ! Guardar primero los valores candidatos y restaurar la configuración local aun si falla.
    if (status == 0) then
      n_steps_global = n_steps
      integration_time_global = integration_time
      dt_cfl = saved_dt_cfl
      rank_signatures(1,:) = block_bytes
      rank_signatures(2,:) = block_crc64
      n_steps = -1
      integration_time = -1.0d0
      saved_dt_cfl = -1.0d0
      event_applied = -1
      global_shape = -1
      process_shape = -1
      block_bytes = -1_int64
      block_crc64 = 0_int64
      write(parsed,nml=checkpoint,iostat=status)
      if (status == 0) then
        if (any(parsed /= expected)) status = 1
      end if
    end if
    read(expected,nml=checkpoint,iostat=compare_status)
    if (status == 0) status = compare_status
    if (status == 0) then
      if (integration_time_global > final_time) status = 1
      if (status == 0) perturbation_applied = restored_event
    end if
  end subroutine checkpoint_manifest
end module checkpoint_mpi
