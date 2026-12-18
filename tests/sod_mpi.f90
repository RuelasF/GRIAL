program sod_mpi
  use mpi_f08, only: MPI_Init_thread, MPI_Comm_rank, MPI_Comm_size, MPI_Allreduce, MPI_Sendrecv, MPI_Finalize, &
                     MPI_COMM_WORLD, MPI_THREAD_FUNNELED, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_STATUS_IGNORE, MPI_PROC_NULL
  use variables, only: nx, nghost, neq, x, p, u, up, rhs, n_steps, integration_time, dt, final_time, case_id, do_restart
  use variables, only: ny, nz, metric_type, geom_type, use_log_r
  use parameters, only: read_parameter_header
  use initialization, only: initialize_problem
  use equations, only: prim_to_cons
  use evolution, only: calc_rhs, advance_rk_stage, update_adaptive_dt
  implicit none

  integer :: provided, rank, ranks, left_rank, right_rank, i, rk, file_unit
  character(len=1024) :: parameter_file
  character(len=32) :: result_file
  real*8 :: dt_cfl
  real*8, allocatable :: send_halo(:,:), recv_halo(:,:)

  call MPI_Init_thread(MPI_THREAD_FUNNELED, provided)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank)
  call MPI_Comm_size(MPI_COMM_WORLD, ranks)
  if (provided < MPI_THREAD_FUNNELED .or. command_argument_count() /= 1) then
    if (rank == 0) print *, 'Uso: mpirun -np rangos ./sod_mpi archivo.par (requiere MPI_THREAD_FUNNELED)'
    call MPI_Finalize()
    stop 1
  end if

  call get_command_argument(1, parameter_file)
  call read_parameter_header(trim(parameter_file))
  if (case_id /= 1 .or. do_restart) error stop 'sod_mpi requiere un arranque en frio de Sod.'
  call initialize_problem(trim(parameter_file), .false., radial_rank=rank, radial_ranks=ranks)
  if (metric_type /= 'Minkowski' .or. geom_type /= 'Cartesian' .or. &
      ny /= 1 .or. nz /= 1 .or. use_log_r) then
    error stop 'sod_mpi requiere Sod cartesiano 1D en Minkowski.'
  end if

  left_rank = MPI_PROC_NULL
  right_rank = MPI_PROC_NULL
  if (rank > 0) left_rank = rank - 1
  if (rank < ranks - 1) right_rank = rank + 1
  allocate(send_halo(nghost,neq), recv_halo(nghost,neq))
  call update_adaptive_dt()
  call MPI_Allreduce(dt, dt_cfl, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD)

  do i = 1, nx
    call prim_to_cons(p(i,1,1,:), up(i,1,1,:), i, 1, 1)
  end do
  n_steps = 0
  integration_time = 0.0d0
  do while (integration_time < final_time)
    dt = dt_cfl
    if (integration_time + dt > final_time) dt = final_time - integration_time
    n_steps = n_steps + 1
    integration_time = integration_time + dt
    if (rank == 0) write(*,'(A,I0,2(1X,ES25.17E3))') 'Sod step ', n_steps, dt, integration_time
    u = up

    do rk = 1, 3
      ! En los extremos físicos se aplica gradiente cero.
      if (left_rank == MPI_PROC_NULL) then
        p(1-nghost:0,1,1,:) = spread(p(1,1,1,:), dim=1, ncopies=nghost)
      end if
      if (right_rank == MPI_PROC_NULL) then
        p(nx+1:nx+nghost,1,1,:) = spread(p(nx,1,1,:), dim=1, ncopies=nghost)
      end if

      ! Cada intercambio envía en un sentido y recibe del vecino opuesto.
      send_halo = p(nx-nghost+1:nx,1,1,:)
      call MPI_Sendrecv(send_halo, size(send_halo), MPI_DOUBLE_PRECISION, right_rank, 0, &
                        recv_halo, size(recv_halo), MPI_DOUBLE_PRECISION, left_rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
      if (left_rank /= MPI_PROC_NULL) p(1-nghost:0,1,1,:) = recv_halo

      send_halo = p(1:nghost,1,1,:)
      call MPI_Sendrecv(send_halo, size(send_halo), MPI_DOUBLE_PRECISION, left_rank, 1, &
                        recv_halo, size(recv_halo), MPI_DOUBLE_PRECISION, right_rank, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
      if (right_rank /= MPI_PROC_NULL) p(nx+1:nx+nghost,1,1,:) = recv_halo
      call calc_rhs(p, rhs)
      call advance_rk_stage(rk)
    end do
  end do

  write(result_file, '("sod_rank",I0,".dat")') rank
  open(newunit=file_unit, file=result_file, status='new', action='write')
  write(file_unit,'(A)') '# i_global x D tau Sx Sy Sz rho pressure vx vy vz'
  do i = 1, nx
    write(file_unit, '(I0,*(1X,ES25.17E3))') rank*nx+i, x(i), up(i,1,1,:), p(i,1,1,:)
  end do
  close(file_unit)
  call MPI_Finalize()
end program sod_mpi
