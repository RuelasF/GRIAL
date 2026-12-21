program grial_mpi
  use mpi_f08, only: MPI_Init_thread, MPI_Comm_rank, MPI_Comm_size, MPI_Allreduce, &
                     MPI_Sendrecv, MPI_Finalize, MPI_Wtime, MPI_COMM_WORLD, &
                     MPI_THREAD_FUNNELED, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_MAX, MPI_STATUS_IGNORE, MPI_PROC_NULL
  use mpi_f08, only: MPI_Irecv, MPI_Isend, MPI_Waitall, MPI_Request, MPI_STATUSES_IGNORE, &
                     MPI_Bcast, MPI_INTEGER, MPI_LOGICAL, MPI_CHARACTER, MPI_ASYNC_PROTECTS_NONBLOCKING, MPI_F_sync_reg
  use variables, only: nx, ny, nz, x_cell_offset, y_cell_offset, z_cell_offset, nghost, neq, eq_vx, eq_vy, p, u, up, rhs, &
                       n_steps, integration_time, dt, final_time, case_id, do_restart, geom_type, r_min, &
                       checkpoint_interval, next_checkpoint, do_ppi_diagnostics, diagnostic_stride, &
                       eq_de, apply_perturbation, perturbation_applied, perturbation_time, &
                       perturbation_mode, perturbation_amplitude
  use parameters, only: read_parameter_header
  use initialization, only: initialize_problem
  use conditions, only: set_boundary_conditions, inject_density_mode
  use equations, only: prim_to_cons
  use evolution, only: calc_rhs, advance_rk_stage, update_adaptive_dt
  use checkpoint_mpi, only: save_mpi_checkpoint, load_mpi_checkpoint
  use diagnostics_mpi, only: open_mpi_diagnostics, sample_mpi_diagnostics, &
                             record_mpi_perturbation, close_mpi_diagnostics
  implicit none

  integer :: provided, rank, ranks, left_rank, right_rank, i, j, k, rk, state_unit
  character(len=1024) :: parameter_file
  integer :: blocks(3), ix, iy, iz, row, axial_stride, lower_rank, upper_rank, back_rank, front_rank
  integer :: opposite_pole_rank, opposite_axis_rank, polar_base
  integer :: axis, arg_status, read_status, halo_mode
  integer :: checkpoint_status
  integer, parameter :: stop_poll_stride = 32
  integer, parameter :: periodic_save = 1, wall_notice = 2, bad_checkpoint_option = 3
  logical :: split_torus_phi, cylindrical_jet, split_jet_axis
  logical :: checkpoint_options(3), stop_requested
  character(len=1024) :: stop_file, restart_directory
  character(len=48) :: state_file
  character(len=32) :: block_arg, halo_arg
  real*8 :: dt_cfl, loop_start, read_start, write_start
  real*8, allocatable, asynchronous :: send_halo(:,:,:,:), recv_halo(:,:,:,:)
  real*8, allocatable, asynchronous :: send_polar(:,:,:,:), recv_polar(:,:,:,:)
  real*8, allocatable, asynchronous :: send_left(:,:,:,:), recv_right(:,:,:,:)
  real*8, allocatable, asynchronous :: send_lower(:,:,:,:), recv_upper(:,:,:,:)
  real*8, allocatable, asynchronous :: send_axial(:,:,:,:), recv_axial(:,:,:,:)
  real*8, allocatable, asynchronous :: send_back(:,:,:,:), recv_front(:,:,:,:)

  call MPI_Init_thread(MPI_THREAD_FUNNELED, provided)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank)
  call MPI_Comm_size(MPI_COMM_WORLD, ranks)
  if (provided < MPI_THREAD_FUNNELED) call invalid_layout('Se requiere MPI_THREAD_FUNNELED.')
  halo_mode = 1
  if (rank == 0) then
    call get_environment_variable('GRIAL_HALO_MODE', halo_arg, status=arg_status)
    if (arg_status /= 1) then
      halo_mode = -1
      if (arg_status == 0) then
        select case(trim(halo_arg))
        case('blocking')
          halo_mode = 0
        case('', 'nonblocking')
          halo_mode = 1
        end select
      end if
    end if
  end if
  call MPI_Bcast(halo_mode, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
  if (halo_mode < 0) call invalid_layout('GRIAL_HALO_MODE debe ser blocking o nonblocking.')
  if (rank == 0) print '(A)', 'MPI halo mode '//trim(merge('nonblocking', 'blocking   ', halo_mode == 1))
  blocks = [ranks, 1, 1]
  select case(command_argument_count())
  case(1)
    ! La invocación original reparte sólo X.
  case(3,4)
    do axis = 1, command_argument_count()-1
      call get_command_argument(axis+1, block_arg, status=arg_status)
      if (arg_status /= 0 .or. len_trim(block_arg) == 0 .or. verify(trim(block_arg), '0123456789') /= 0) &
        call invalid_layout('Los rangos por direccion deben ser enteros positivos.')
      read(block_arg, *, iostat=read_status) blocks(axis)
      if (read_status /= 0 .or. blocks(axis) < 1) &
        call invalid_layout('Los rangos por direccion deben ser enteros positivos.')
    end do
  case default
    call invalid_layout('Indique rangos_x rangos_y y opcionalmente rangos_z.')
  end select
  if (mod(ranks, blocks(1)) /= 0) call invalid_layout('El producto del reparto debe coincidir con los rangos MPI.')
  if (mod(ranks/blocks(1), blocks(2)) /= 0 .or. ranks/blocks(1)/blocks(2) /= blocks(3)) &
    call invalid_layout('El producto del reparto debe coincidir con los rangos MPI.')

  ix = mod(rank, blocks(1))
  row = rank / blocks(1)
  iy = mod(row, blocks(2))
  iz = row / blocks(2)
  axial_stride = blocks(1)*blocks(2)
  call get_command_argument(1, parameter_file)
  call read_parameter_header(trim(parameter_file))
  if (do_restart) call invalid_layout('En MPI use el .par original y GRIAL_RESTART_DIR para reanudar.')
  call initialize_problem(trim(parameter_file), .false., radial_rank=ix, radial_ranks=blocks(1), &
                          polar_rank=iy, polar_ranks=blocks(2), axial_rank=iz, axial_ranks=blocks(3))
  ! Collective modes follow rank zero, even when the launch environment differs.
  checkpoint_options = .false.
  restart_directory = ''
  if (rank == 0) then
    call get_environment_variable('GRIAL_CHECKPOINT_PERIODIC', block_arg, status=arg_status)
    if (arg_status == 0) then
      select case(trim(block_arg))
      case('1')
        checkpoint_options(periodic_save) = .true.
      case('', '0')
      case default
        checkpoint_options(bad_checkpoint_option) = .true.
      end select
    else if (arg_status /= 1) then
      checkpoint_options(bad_checkpoint_option) = .true.
    end if
    call get_environment_variable('GRIAL_RESTART_DIR', restart_directory, status=arg_status)
    if (arg_status /= 0 .and. arg_status /= 1) checkpoint_options(bad_checkpoint_option) = .true.
    call get_environment_variable('GRIAL_STOP_FILE', stop_file, status=arg_status)
    if (arg_status == 0) then
      checkpoint_options(wall_notice) = len_trim(stop_file) > 0
    else if (arg_status /= 1) then
      checkpoint_options(bad_checkpoint_option) = .true.
    end if
  end if
  call MPI_Bcast(checkpoint_options, size(checkpoint_options), MPI_LOGICAL, 0, MPI_COMM_WORLD)
  if (checkpoint_options(bad_checkpoint_option)) &
    call invalid_layout('Revise GRIAL_CHECKPOINT_PERIODIC (0 o 1), GRIAL_STOP_FILE y GRIAL_RESTART_DIR.')
  call MPI_Bcast(restart_directory, len(restart_directory), MPI_CHARACTER, 0, MPI_COMM_WORLD)
  next_checkpoint = huge(next_checkpoint)
  if (checkpoint_options(periodic_save)) next_checkpoint = checkpoint_interval
  stop_requested = .false.
  split_torus_phi = blocks(3) > 1 .and. (case_id == 12 .or. case_id == 15)
  cylindrical_jet = case_id == 5 .and. trim(geom_type) == 'Cylindrical'
  split_jet_axis = cylindrical_jet .and. blocks(2) > 1 .and. ix == 0 .and. r_min == 0.0d0

  left_rank = MPI_PROC_NULL
  right_rank = MPI_PROC_NULL
  if (case_id == 4 .or. case_id == 6) then
    ! KHI y convergencia son periódicos también en X.
    left_rank = row*blocks(1) + modulo(ix-1, blocks(1))
    right_rank = row*blocks(1) + modulo(ix+1, blocks(1))
  else
    if (ix > 0) left_rank = rank - 1
    if (ix < blocks(1)-1) right_rank = rank + 1
  end if
  allocate(send_halo(nghost,ny,nz,neq), recv_halo(nghost,ny,nz,neq))
  polar_base = iz*axial_stride + ix
  if (split_jet_axis) opposite_axis_rank = polar_base + modulo(iy+blocks(2)/2, blocks(2))*blocks(1)

  lower_rank = MPI_PROC_NULL
  upper_rank = MPI_PROC_NULL
  if (blocks(2) > 1) then
    if (cylindrical_jet .or. all(case_id /= [5, 11, 12, 14, 15])) then
      lower_rank = polar_base + modulo(iy-1, blocks(2))*blocks(1)
      upper_rank = polar_base + modulo(iy+1, blocks(2))*blocks(1)
    else
      if (iy > 0) lower_rank = rank - blocks(1)
      if (iy < blocks(2)-1) upper_rank = rank + blocks(1)
    end if
  end if
  if (blocks(2) > 1 .or. split_torus_phi) &
    allocate(send_polar(nx,nghost,nz,neq), recv_polar(nx,nghost,nz,neq))
  if (halo_mode == 1) then
    allocate(send_left(nghost,ny,nz,neq), recv_right(nghost,ny,nz,neq))
    if (blocks(2) > 1) allocate(send_lower(nx,nghost,nz,neq), recv_upper(nx,nghost,nz,neq))
  end if
  if (split_torus_phi) then
    ! En cada polo, la media vuelta en phi cae entera en otro bloque del mismo anillo.
    opposite_pole_rank = modulo(rank, axial_stride) + modulo(iz+blocks(3)/2, blocks(3))*axial_stride
  end if

  back_rank = MPI_PROC_NULL
  front_rank = MPI_PROC_NULL
  if (blocks(3) > 1) then
    if (case_id == 4 .or. case_id == 10 .or. case_id == 13 .or. split_torus_phi) then
      back_rank = modulo(rank, axial_stride) + modulo(iz-1, blocks(3))*axial_stride
      front_rank = modulo(rank, axial_stride) + modulo(iz+1, blocks(3))*axial_stride
    else
      if (iz > 0) back_rank = rank - axial_stride
      if (iz < blocks(3)-1) front_rank = rank + axial_stride
    end if
    allocate(send_axial(nx,ny,nghost,neq), recv_axial(nx,ny,nghost,neq))
    if (halo_mode == 1) allocate(send_back(nx,ny,nghost,neq), recv_front(nx,ny,nghost,neq))
  end if

  if (rank == 0) write(*,'(A,2(1X,I0))') 'MPI blocks X Y', blocks(1:2)
  if (rank == 0 .and. blocks(3) > 1) write(*,'(A,1X,I0)') 'MPI blocks Z', blocks(3)
  if (len_trim(restart_directory) > 0) then
    read_start = MPI_Wtime()
    call load_mpi_checkpoint(trim(restart_directory), rank, ranks, blocks, dt_cfl, checkpoint_status)
    if (checkpoint_status /= 0) call invalid_layout('MPI restart: checkpoint rechazado.')
    if (rank == 0) write(*,'(A,1X,I0,3(1X,ES25.17E3))') &
      'MPI restart', n_steps, integration_time, dt_cfl, MPI_Wtime()-read_start
    if (checkpoint_options(periodic_save)) then
      next_checkpoint = max(integration_time + (checkpoint_interval - modulo(integration_time,checkpoint_interval)), &
                            nearest(integration_time,1.0d0))
    end if
  else
    call update_adaptive_dt()
    call MPI_Allreduce(dt, dt_cfl, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD)
    call synchronize_conservatives()
    n_steps = 0
    integration_time = 0.0d0
  end if
  if (rank == 0) write(*,'(A,1X,ES25.17E3)') 'MPI dt_cfl', dt_cfl
  write(state_file, '("grial_rank",I0,".bin")') rank
  open(newunit=state_unit, file=state_file, status='new', action='write', access='stream', form='unformatted')
  if (do_ppi_diagnostics) then
    call open_mpi_diagnostics(rank, nz*blocks(3) > 1)
    if (n_steps == 0) call sample_mpi_diagnostics(rank)
  end if
  loop_start = MPI_Wtime()
  do while (integration_time < final_time)
    dt = dt_cfl
    if (integration_time + dt > final_time) dt = final_time - integration_time
    if (apply_perturbation .and. .not. perturbation_applied .and. integration_time >= perturbation_time) &
      call apply_mpi_density_mode()
    n_steps = n_steps + 1
    integration_time = integration_time + dt
    if (rank == 0) write(*,'(A,I0,2(1X,ES25.17E3))') 'MPI step ', n_steps, dt, integration_time
    !$OMP PARALLEL DO PRIVATE(i,j,k)
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          u(i,j,k,:) = up(i,j,k,:)
        end do
      end do
    end do
    !$OMP END PARALLEL DO
    do rk = 1, 3
      if (halo_mode == 1) then
        call exchange_face_halos_nonblocking()
      else
        call exchange_radial_halos()
        if (blocks(2) > 1) call exchange_polar_halos()
        if (blocks(3) > 1) call exchange_axial_halos()
      end if
      if (split_torus_phi) call exchange_pole_halos()
      if (split_jet_axis) call exchange_jet_axis_halos()
      call set_boundary_conditions(p, left_rank == MPI_PROC_NULL .and. .not. split_jet_axis, right_rank == MPI_PROC_NULL, &
                                   lower_rank == MPI_PROC_NULL .and. .not. split_torus_phi, &
                                   upper_rank == MPI_PROC_NULL .and. .not. split_torus_phi, &
                                   back_rank == MPI_PROC_NULL, front_rank == MPI_PROC_NULL)
      call calc_rhs(p, rhs)
      call advance_rk_stage(rk)
    end do

    if (do_ppi_diagnostics .and. (mod(n_steps,diagnostic_stride) == 0 .or. integration_time >= final_time)) &
      call sample_mpi_diagnostics(rank)
    if (checkpoint_options(wall_notice)) then
      if (n_steps == 1 .or. mod(n_steps,stop_poll_stride) == 0 .or. integration_time >= final_time) then
        if (rank == 0) inquire(file=trim(stop_file), exist=stop_requested)
        call MPI_Bcast(stop_requested, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
      end if
    end if
    if (stop_requested .or. (checkpoint_options(periodic_save) .and. integration_time >= next_checkpoint)) then
      write_start = MPI_Wtime()
      call save_mpi_checkpoint(rank, ranks, blocks, dt_cfl, checkpoint_status)
      if (rank == 0 .and. checkpoint_status == 0) write(*,'(A,1X,I0,1X,ES25.17E3)') &
        'MPI checkpoint_seconds', n_steps, MPI_Wtime()-write_start
      if (checkpoint_status /= 0) then
        call MPI_Finalize()
        stop 1
      end if
      if (stop_requested) exit
      ! Si dt cruza varios intervalos, publicar una sola vez el estado de este paso.
      next_checkpoint = max(next_checkpoint + checkpoint_interval, &
                            integration_time + (checkpoint_interval - modulo(integration_time,checkpoint_interval)), &
                            nearest(integration_time,1.0d0))
    end if
  end do
  if (rank == 0 .and. stop_requested) write(*,'(A,1X,I0,1X,ES25.17E3)') 'MPI stop wall_notice', n_steps, integration_time
  write(*,'(A,I0,1X,ES25.17E3)') 'MPI loop ', rank, MPI_Wtime()-loop_start

  if (stop_requested) then
    ! El checkpoint de cierre ya contiene los campos del último paso.
    close(state_unit, status='delete')
  else
    ! Cabecera seguida de conservadas y primitivas en orden Fortran, sin fantasmas.
    write(state_unit) x_cell_offset, nx, ny, nz
    if (blocks(2) > 1) write(state_unit) y_cell_offset
    if (blocks(3) > 1) write(state_unit) z_cell_offset
    write(state_unit) up, p(1:nx,1:ny,1:nz,:)
    close(state_unit)
  end if
  if (do_ppi_diagnostics) call close_mpi_diagnostics(rank)
  call MPI_Finalize()

contains

  subroutine synchronize_conservatives()
    integer :: i, j, k

    !$OMP PARALLEL DO PRIVATE(i,j,k)
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          call prim_to_cons(p(i,j,k,:), up(i,j,k,:), i, j, k)
        end do
      end do
    end do
    !$OMP END PARALLEL DO
  end subroutine synchronize_conservatives

  subroutine apply_mpi_density_mode()
    real*8 :: local_peak, global_peak

    local_peak = maxval(p(1:nx,1:ny,1:nz,eq_de))
    call MPI_Allreduce(local_peak, global_peak, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD)
    call inject_density_mode(p, perturbation_mode, perturbation_amplitude, rho_peak=global_peak)
    call synchronize_conservatives()
    perturbation_applied = .true.
    if (rank == 0) write(*,'(A,I0,2(1X,ES25.17E3))') &
      'MPI density mode after step ', n_steps, integration_time, perturbation_amplitude
    if (do_ppi_diagnostics) call record_mpi_perturbation(rank)
  end subroutine apply_mpi_density_mode

  subroutine invalid_layout(message)
    character(len=*), intent(in) :: message
    if (rank == 0) then
      print *, message
      print *, 'Uso: mpirun -np procesos ./grial_mpi archivo.par [rangos_x rangos_y [rangos_z]]'
    end if
    call MPI_Finalize()
    stop 1
  end subroutine invalid_layout

  subroutine exchange_face_halos_nonblocking()
    type(MPI_Request) :: requests(12)
    integer :: count
    logical :: include_z

    include_z = blocks(3) > 1

    call MPI_Irecv(recv_halo, size(recv_halo), MPI_DOUBLE_PRECISION, left_rank, 0, MPI_COMM_WORLD, requests(1))
    call MPI_Irecv(recv_right, size(recv_right), MPI_DOUBLE_PRECISION, right_rank, 1, MPI_COMM_WORLD, requests(2))
    count = 4
    if (blocks(2) > 1) then
      call MPI_Irecv(recv_polar, size(recv_polar), MPI_DOUBLE_PRECISION, lower_rank, 2, MPI_COMM_WORLD, requests(5))
      call MPI_Irecv(recv_upper, size(recv_upper), MPI_DOUBLE_PRECISION, upper_rank, 3, MPI_COMM_WORLD, requests(6))
      count = 8
    end if

    if (include_z) then
      call MPI_Irecv(recv_axial, size(recv_axial), MPI_DOUBLE_PRECISION, back_rank, 4, &
                     MPI_COMM_WORLD, requests(count+1))
      call MPI_Irecv(recv_front, size(recv_front), MPI_DOUBLE_PRECISION, front_rank, 5, &
                     MPI_COMM_WORLD, requests(count+2))
    end if

    ! Las caras se empaquetan desde el interior, sin depender de otros halos.
    send_halo = p(nx-nghost+1:nx,1:ny,1:nz,:)
    send_left = p(1:nghost,1:ny,1:nz,:)
    call MPI_Isend(send_halo, size(send_halo), MPI_DOUBLE_PRECISION, right_rank, 0, MPI_COMM_WORLD, requests(3))
    call MPI_Isend(send_left, size(send_left), MPI_DOUBLE_PRECISION, left_rank, 1, MPI_COMM_WORLD, requests(4))
    if (blocks(2) > 1) then
      send_polar = p(1:nx,ny-nghost+1:ny,1:nz,:)
      send_lower = p(1:nx,1:nghost,1:nz,:)
      call MPI_Isend(send_polar, size(send_polar), MPI_DOUBLE_PRECISION, upper_rank, 2, MPI_COMM_WORLD, requests(7))
      call MPI_Isend(send_lower, size(send_lower), MPI_DOUBLE_PRECISION, lower_rank, 3, MPI_COMM_WORLD, requests(8))
    end if

    if (include_z) then
      send_axial = p(1:nx,1:ny,nz-nghost+1:nz,:)
      send_back = p(1:nx,1:ny,1:nghost,:)
      call MPI_Isend(send_axial, size(send_axial), MPI_DOUBLE_PRECISION, front_rank, 4, &
                     MPI_COMM_WORLD, requests(count+3))
      call MPI_Isend(send_back, size(send_back), MPI_DOUBLE_PRECISION, back_rank, 5, &
                     MPI_COMM_WORLD, requests(count+4))
      count = count + 4
    end if

    call MPI_Waitall(count, requests(1:count), MPI_STATUSES_IGNORE)
    if (.not. MPI_ASYNC_PROTECTS_NONBLOCKING) then
      call MPI_F_sync_reg(send_halo)
      call MPI_F_sync_reg(send_left)
      call MPI_F_sync_reg(recv_halo)
      call MPI_F_sync_reg(recv_right)
      if (blocks(2) > 1) then
        call MPI_F_sync_reg(send_polar)
        call MPI_F_sync_reg(send_lower)
        call MPI_F_sync_reg(recv_polar)
        call MPI_F_sync_reg(recv_upper)
      end if
      if (include_z) then
        call MPI_F_sync_reg(send_axial)
        call MPI_F_sync_reg(send_back)
        call MPI_F_sync_reg(recv_axial)
        call MPI_F_sync_reg(recv_front)
      end if
    end if
    if (left_rank /= MPI_PROC_NULL) p(1-nghost:0,1:ny,1:nz,:) = recv_halo
    if (right_rank /= MPI_PROC_NULL) p(nx+1:nx+nghost,1:ny,1:nz,:) = recv_right
    if (blocks(2) > 1) then
      if (lower_rank /= MPI_PROC_NULL) p(1:nx,1-nghost:0,1:nz,:) = recv_polar
      if (upper_rank /= MPI_PROC_NULL) p(1:nx,ny+1:ny+nghost,1:nz,:) = recv_upper
    end if
    if (include_z) then
      if (back_rank /= MPI_PROC_NULL) p(1:nx,1:ny,1-nghost:0,:) = recv_axial
      if (front_rank /= MPI_PROC_NULL) p(1:nx,1:ny,nz+1:nz+nghost,:) = recv_front
    end if
  end subroutine exchange_face_halos_nonblocking

  subroutine exchange_radial_halos()
    send_halo = p(nx-nghost+1:nx,1:ny,1:nz,:)
    call MPI_Sendrecv(send_halo, size(send_halo), MPI_DOUBLE_PRECISION, right_rank, 0, &
                      recv_halo, size(recv_halo), MPI_DOUBLE_PRECISION, left_rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    if (left_rank /= MPI_PROC_NULL) p(1-nghost:0,1:ny,1:nz,:) = recv_halo

    send_halo = p(1:nghost,1:ny,1:nz,:)
    call MPI_Sendrecv(send_halo, size(send_halo), MPI_DOUBLE_PRECISION, left_rank, 1, &
                      recv_halo, size(recv_halo), MPI_DOUBLE_PRECISION, right_rank, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    if (right_rank /= MPI_PROC_NULL) p(nx+1:nx+nghost,1:ny,1:nz,:) = recv_halo
  end subroutine exchange_radial_halos

  subroutine exchange_jet_axis_halos()
    send_halo = p(nghost:1:-1,1:ny,1:nz,:)
    call MPI_Sendrecv(send_halo, size(send_halo), MPI_DOUBLE_PRECISION, opposite_axis_rank, 8, &
                      recv_halo, size(recv_halo), MPI_DOUBLE_PRECISION, opposite_axis_rank, 8, &
                      MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    recv_halo(:,:,:,eq_vx) = -recv_halo(:,:,:,eq_vx)
    p(1-nghost:0,1:ny,1:nz,:) = recv_halo
  end subroutine exchange_jet_axis_halos

  subroutine exchange_polar_halos()
    ! Cada RHS barre líneas de un eje. Sólo las caras, sin esquinas, alimentan sus plantillas.
    send_polar = p(1:nx,ny-nghost+1:ny,1:nz,:)
    call MPI_Sendrecv(send_polar, size(send_polar), MPI_DOUBLE_PRECISION, upper_rank, 2, &
                      recv_polar, size(recv_polar), MPI_DOUBLE_PRECISION, lower_rank, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    if (lower_rank /= MPI_PROC_NULL) p(1:nx,1-nghost:0,1:nz,:) = recv_polar

    send_polar = p(1:nx,1:nghost,1:nz,:)
    call MPI_Sendrecv(send_polar, size(send_polar), MPI_DOUBLE_PRECISION, lower_rank, 3, &
                      recv_polar, size(recv_polar), MPI_DOUBLE_PRECISION, upper_rank, 3, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    if (upper_rank /= MPI_PROC_NULL) p(1:nx,ny+1:ny+nghost,1:nz,:) = recv_polar
  end subroutine exchange_polar_halos

  subroutine exchange_pole_halos()
    if (lower_rank == MPI_PROC_NULL) then
      send_polar = p(1:nx,nghost:1:-1,1:nz,:)
      call MPI_Sendrecv(send_polar, size(send_polar), MPI_DOUBLE_PRECISION, opposite_pole_rank, 6, &
                        recv_polar, size(recv_polar), MPI_DOUBLE_PRECISION, opposite_pole_rank, 6, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE)
      recv_polar(:,:,:,eq_vy) = -recv_polar(:,:,:,eq_vy)
      p(1:nx,1-nghost:0,1:nz,:) = recv_polar
    end if
    if (upper_rank == MPI_PROC_NULL) then
      send_polar = p(1:nx,ny:ny-nghost+1:-1,1:nz,:)
      call MPI_Sendrecv(send_polar, size(send_polar), MPI_DOUBLE_PRECISION, opposite_pole_rank, 7, &
                        recv_polar, size(recv_polar), MPI_DOUBLE_PRECISION, opposite_pole_rank, 7, &
                        MPI_COMM_WORLD, MPI_STATUS_IGNORE)
      recv_polar(:,:,:,eq_vy) = -recv_polar(:,:,:,eq_vy)
      p(1:nx,ny+1:ny+nghost,1:nz,:) = recv_polar
    end if
  end subroutine exchange_pole_halos

  subroutine exchange_axial_halos()
    send_axial = p(1:nx,1:ny,nz-nghost+1:nz,:)
    call MPI_Sendrecv(send_axial, size(send_axial), MPI_DOUBLE_PRECISION, front_rank, 4, &
                      recv_axial, size(recv_axial), MPI_DOUBLE_PRECISION, back_rank, 4, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    if (back_rank /= MPI_PROC_NULL) p(1:nx,1:ny,1-nghost:0,:) = recv_axial

    send_axial = p(1:nx,1:ny,1:nghost,:)
    call MPI_Sendrecv(send_axial, size(send_axial), MPI_DOUBLE_PRECISION, back_rank, 5, &
                      recv_axial, size(recv_axial), MPI_DOUBLE_PRECISION, front_rank, 5, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    if (front_rank /= MPI_PROC_NULL) p(1:nx,1:ny,nz+1:nz+nghost,:) = recv_axial
  end subroutine exchange_axial_halos
end program grial_mpi
