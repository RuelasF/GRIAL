! =======================================================================================
! Módulo: initialization (Configuración de la Malla y Parámetros del Problema)
! ---------------------------------------------------------------------------------------
! Este módulo orquesta el arranque de la simulación. Se encarga de alojar dinámicamente
! la memoria RAM según la resolución deseada, construir la malla espacial (Grid) asegurando
! una topología Cell-Centered, y establecer el entorno físico base.
! =======================================================================================
module initialization
  use variables
  use metrics
  use conditions
  use fluxes
  use parameters, only: read_parameter_file, validate_parameters, print_parameter_summary
  implicit none
  private
  public :: initialize_problem, choose_numerical_architecture, allocate_and_grid, &
            precalculate_metric_cache

contains

  ! Subrutina: choose_numerical_architecture
  ! Deriva la arquitectura espacial a partir de los IDs leidos del archivo .par.
  subroutine choose_numerical_architecture()
    ! Los identificadores se configuran desde el archivo .par. Esta rutina
    ! solamente deriva nghost y los nombres usados por las salidas.
    select case(rec_method_id)
    case(REC_GODUNOV)
      scheme_name = 'godunov'
      nghost = 1
    case(REC_TVD)
      nghost = 2
      select case(tvd_limiter_id)
      case(LIM_MINMOD)
        scheme_name = 'minmod'
      case(LIM_SUPERBEE)
        scheme_name = 'superbee'
      case(LIM_MC)
        scheme_name = 'mc'
      case default
        write(*,*) 'Invalid TVD limiter identifier.'
        error stop 1
      end select
    case(REC_WENO3)
      scheme_name = 'weno3'
      nghost = 2
    case(REC_MP5)
      scheme_name = 'mp5'
      nghost = 3
    case(REC_WENO5)
      scheme_name = 'weno5'
      nghost = 3
    case default
      write(*,*) 'Invalid reconstruction identifier.'
      error stop 1
    end select

    ! The five-cell sensor reads i-2 at face i=0. Boundary filling writes
    ! 1-nghost:0, so nghost=2 leaves index -2 stale even though it is allocated.
    ! TVD/WENO3 without the sensor only need two *filled* layers.
    if (use_shock_sensor .and. rec_method_id /= REC_GODUNOV) nghost=max(nghost,3)

    select case(riemann_solver_id)
    case(RS_HLLE)
      solver_name = 'hlle'
    case(RS_HLLC)
      if (is_mhd) then
        riemann_solver_id = RS_HLLD
        solver_name = 'hlld'
        print *, ">> INFO: MHD activado. Cambiando HLLC por HLLD automáticamente."
      else
        solver_name = 'hllc'
      end if
    case default
      write(*,*) 'Invalid Riemann-solver identifier.'
      error stop 1
    end select

    ! Unimos los nombres (Ej. 'weno5_hllc' o 'mp5_hlle')
    scheme_name = trim(scheme_name) // '_' // trim(solver_name)

    print *, "=========================================="
    print *, "Selected Architecture: ", trim(scheme_name)
    print *, "Ghost cells depth set to: ", nghost
  end subroutine choose_numerical_architecture


  ! Subrutina: allocate_and_grid
  ! Genera la malla computacional utilizando topología 'Cell-Centered'.
  subroutine allocate_and_grid(radial_rank, radial_ranks, polar_rank, polar_ranks, axial_rank, axial_ranks)
    integer, intent(in), optional :: radial_rank, radial_ranks, polar_rank, polar_ranks, axial_rank, axial_ranks
    integer :: i, j, k
    real*8 :: min_dist, r_horizon_coord, r_horizon_phys, horizon_spin

    ! Límites lógicos (computacionales) dependientes de la malla
    x_min = radius_to_x(r_min)
    x_max = radius_to_x(r_max)

    ! Prevención de división por cero para dominios degradados (ej. casos 1D o 2D)
    dx = (x_max - x_min) / dble(max(1, nx))
    dy = (y_max - y_min) / dble(max(1, ny))
    dz = (z_max - z_min) / dble(max(1, nz))

    if (r_shift > 0.0d0) then
      if (x_min - (dble(nghost) + 0.5d0)*dx <= log(r_shift)) then
        error stop 'r_shift deja radios no positivos en las celdas fantasma interiores.'
      end if
      if (dx <= spacing(x_max) .or. x_max + dble(nghost)*dx >= log(huge(x_max))) then
        error stop 'r_shift produce una malla radial fuera de la precision o rango numerico.'
      end if
    end if

    ! dx conserva el espaciado de la malla global antes de dividir nx.
    x_cell_offset = 0
    if (present(radial_rank) .neqv. present(radial_ranks)) error stop 'Se requiere rango y total de rangos.'
    if (present(radial_rank)) then
      if (radial_ranks < 1 .or. radial_rank < 0 .or. radial_rank >= radial_ranks) error stop 'Rango radial fuera de dominio.'
      if (mod(nx, radial_ranks) /= 0 .or. nx/radial_ranks < nghost) then
        error stop 'MPI radial requiere nx divisible por el numero de rangos y al menos nghost celdas por rango.'
      end if
      nx = nx / radial_ranks
      x_cell_offset = radial_rank * nx
    end if

    y_cell_offset = 0
    y_cells_above = 0
    if (present(polar_rank) .neqv. present(polar_ranks)) error stop 'Se requiere rango y total de rangos polares.'
    if (present(polar_rank)) then
      if (polar_ranks < 1 .or. polar_rank < 0 .or. polar_rank >= polar_ranks) error stop 'Rango polar fuera de dominio.'
      if (polar_ranks > 1) then
        if (mod(ny, polar_ranks) /= 0 .or. ny/polar_ranks < max(2,nghost)) then
          error stop 'MPI polar requiere ny divisible por rangos_y y al menos max(2,nghost) celdas por rango.'
        end if
        ny = ny / polar_ranks
        y_cell_offset = polar_rank * ny
        y_cells_above = (polar_ranks - 1 - polar_rank) * ny
      end if
    end if

    z_cell_offset = 0
    if (present(axial_rank) .neqv. present(axial_ranks)) error stop 'Se requiere rango y total de rangos axiales.'
    if (present(axial_rank)) then
      if (axial_ranks < 1 .or. axial_rank < 0 .or. axial_rank >= axial_ranks) error stop 'Rango axial fuera de dominio.'
      if (axial_ranks > 1) then
        if (mod(nz, axial_ranks) /= 0 .or. nz/axial_ranks < max(2,nghost)) then
          error stop 'MPI axial requiere nz divisible por rangos_z y al menos max(2,nghost) celdas por rango.'
        end if
        nz = nz / axial_ranks
        z_cell_offset = axial_rank * nz
      end if
    end if

    ! Asignación dinámica de memoria geométrica tridimensional
    allocate(x(-nghost:nx+nghost), x_face(0:nx))
    allocate(y(-nghost:ny+nghost), y_face(0:ny))
    allocate(z(-nghost:nz+nghost), z_face(0:nz))

    ! -------------------------------------------------------------
    ! Generación de Malla en X (Radial)
    ! -------------------------------------------------------------
    do i = 0, nx
      x_face(i) = x_min + dble(x_cell_offset + i) * dx
    end do
    do i = -nghost, nx+nghost
      x(i) = x_min + (dble(x_cell_offset + i) - 0.5d0) * dx
    end do

    ! -------------------------------------------------------------
    ! Localizador de sondas para Agujeros Negros
    ! -------------------------------------------------------------
    if (.not. present(radial_rank) .and. trim(metric_type) /= 'Minkowski' .and. bh_mass > 0.0d0) then
      ! EF representa Schwarzschild (a=0); KS admite el Kerr general.
      horizon_spin = 0.0d0
      if (trim(metric_type) == 'Kerr-Schild') horizon_spin = a_spin
      r_horizon_phys = event_horizon_radius(bh_mass, horizon_spin)

      ! Adaptamos la coordenada de búsqueda a la topología elegida
      r_horizon_coord = radius_to_x(r_horizon_phys)

      if (r_horizon_coord < x_face(0)) then
        ! El horizonte está excisado: la primera celda es la sonda exterior.
        idx_horizon = 0
        idx_probe = 1
        print *, 'Event Horizon lies below the inner grid boundary: r_+ = ', &
                 r_horizon_phys
      else if (r_horizon_coord > x_face(nx)) then
        ! No existe una celda causalmente exterior al horizonte en el dominio.
        idx_horizon = 0
        idx_probe = 0
        print *, 'WARNING: Event Horizon lies beyond the outer grid boundary: r_+ = ', &
                 r_horizon_phys
      else
        min_dist = huge(1.0d0)
        idx_horizon = 1
        do i = 1, nx
          if (abs(x(i) - r_horizon_coord) < min_dist) then
            min_dist = abs(x(i) - r_horizon_coord)
            idx_horizon = i
          end if
        end do

        ! Primera celda cuyo centro se encuentra fuera de r_+.
        idx_probe = 0
        do i = 1, nx
          if (x(i) >= r_horizon_coord) then
            idx_probe = i
            exit
          end if
        end do

        if (use_log_r) then
          print *, 'Event Horizon r_+ = ', r_horizon_phys, &
                   ' mapped nearest to cell ', idx_horizon, &
                   ' (r = ', radius_from_x(x(idx_horizon)), ')'
          if (idx_probe > 0) print *, 'Accretion Probe mapped to cell ', idx_probe, &
                                      ' (r = ', radius_from_x(x(idx_probe)), ')'
        else
          print *, 'Event Horizon r_+ = ', r_horizon_phys, &
                   ' mapped nearest to cell ', idx_horizon, &
                   ' (r = ', x(idx_horizon), ')'
          if (idx_probe > 0) print *, 'Accretion Probe mapped to cell ', idx_probe, &
                                      ' (r = ', x(idx_probe), ')'
        end if
      end if

      if (do_mdot_extraction .and. idx_probe == 0) then
        write(*,*) 'CRITICAL ERROR: no grid-cell center lies outside the event horizon.'
        error stop 1
      end if
    else
      idx_horizon = 0
      idx_probe = 0
    end if

    ! -------------------------------------------------------------
    ! Generación de Malla en Y (Polar / Sagital)
    ! -------------------------------------------------------------
    do j = 0, ny
      y_face(j) = y_min + dble(y_cell_offset + j) * dy
    end do
    do j = -nghost, ny+nghost
      y(j) = y_min + (dble(y_cell_offset + j) - 0.5d0) * dy
    end do

    ! -------------------------------------------------------------
    ! Generación de Malla en Z (Azimutal / Ecuatorial)
    ! -------------------------------------------------------------
    do k = 0, nz
      z_face(k) = z_min + dble(z_cell_offset + k) * dz
    end do
    do k = -nghost, nz+nghost
      z(k) = z_min + (dble(z_cell_offset + k) - 0.5d0) * dz
    end do

    ! -------------------------------------------------------------
    ! ALOJAMIENTO MASIVO (4D SoA: [X, Y, Z, Ecuaciones])
    ! -------------------------------------------------------------
    allocate(u(1:nx,1:ny,1:nz,neq))
    allocate(up(1:nx,1:ny,1:nz,neq))
    allocate(rhs(1:nx,1:ny,1:nz,neq))
    allocate(p(-nghost:nx+nghost,-nghost:ny+nghost,-nghost:nz+nghost,neq))

    ! Etiquetas de exportación para software de visualización (VisIt, Paraview)
    if (.not. allocated(var_names)) allocate(var_names(neq))
    var_names(eq_de) = 'Density'
    var_names(eq_pr) = 'Pressure'
    var_names(eq_vx) = 'Velocity_X'
    var_names(eq_vy) = 'Velocity_Y'
    var_names(eq_vz) = 'Velocity_Z'

    ! ==========================================================
    ! ALOCACIÓN DE LA CACHÉ DE MÉTRICA
    ! ==========================================================
    ! 1. Centros (1:nx, 1:ny)
    allocate(alpha_c(1:nx, 1:ny))
    allocate(beta_c(3, 1:nx, 1:ny))
    allocate(gamma_c(3, 3, 1:nx, 1:ny))
    allocate(gamma_inv_c(3, 3, 1:nx, 1:ny))
    allocate(gmunu_c(0:3, 0:3, 1:nx, 1:ny))
    allocate(sqrt_gamma_c(1:nx, 1:ny))
    allocate(chris_c(0:3, 0:3, 0:3, 1:nx, 1:ny))
    allocate(dg_c(0:3, 0:3, 1:3, 1:nx, 1:ny))
    allocate(dlna_c(0:3, 1:nx, 1:ny))

    ! 2. Interfaces X (1:nx+1, 1:ny)
    allocate(alpha_f_x(1:nx+1, 1:ny))
    allocate(beta_f_x(3, 1:nx+1, 1:ny))
    allocate(gamma_f_x(3, 3, 1:nx+1, 1:ny))
    allocate(sqrt_gamma_f_x(1:nx+1, 1:ny))

    ! 3. Interfaces Y (1:nx, 1:ny+1)
    if (ny > 1) then
      allocate(alpha_f_y(1:nx, 1:ny+1))
      allocate(beta_f_y(3, 1:nx, 1:ny+1))
      allocate(gamma_f_y(3, 3, 1:nx, 1:ny+1))
      allocate(sqrt_gamma_f_y(1:nx, 1:ny+1))
    end if

    ! 4. Interfaces Z (1:nx, 1:ny)
    if (nz > 1) then
      allocate(alpha_f_z(1:nx, 1:ny))
      allocate(beta_f_z(3, 1:nx, 1:ny))
      allocate(gamma_f_z(3, 3, 1:nx, 1:ny))
      allocate(sqrt_gamma_f_z(1:nx, 1:ny))
    end if

  end subroutine allocate_and_grid

  subroutine precalculate_metric_cache()
    use variables
    implicit none
    integer :: i, j, ii, jj
    real*8  :: a, b(3), g(3,3), gmunu_loc(0:3,0:3)
    real*8  :: det_local, dlna_local(0:3)
    real*8  :: chris_local(0:3,0:3,0:3), dg_local(0:3,0:3,1:3)

    print *, "--> Pre-calculando Caché de Métrica 3+1 ..."

    ! ========================================================
    ! 1. MÉTRICA EN LOS CENTROS CELULARES
    ! ========================================================
    !$OMP PARALLEL DO PRIVATE(i, j, a, b, g, gmunu_loc, det_local, dlna_local, chris_local, dg_local) COLLAPSE(2)
    do j = 1, ny
      do i = 1, nx
        ! Llamada estricta por keywords. Extraemos dlnalpha y el det_local EXACTO desde aquí.
        call calculate_metric(x(i), y(j), alpha=a, beta=b, gamma=g, gmunu=gmunu_loc, det=det_local, dlnalpha=dlna_local)
        call calculate_christoffel_symbols(x(i), y(j), chris_local)
        call calculate_metric_derivatives(x(i), y(j), dg_local)

        alpha_c(i,j) = a
        beta_c(:,i,j) = b(:)
        gamma_c(:,:,i,j) = g(:,:)
        gmunu_c(:,:,i,j) = gmunu_loc(:,:)

        ! --- CÁLCULO DE LA INVERSA ESPACIAL (Fórmula ADM) ---
        ! Relación exacta: gamma^ij = g^ij + (beta^i * beta^j) / alpha^2
        ! Usando gmunu_loc que contiene la métrica 4D contravariante g^munu
        do ii = 1, 3
          do jj = 1, 3
            gamma_inv_c(ii,jj,i,j) = gmunu_loc(ii,jj) + (b(ii) * b(jj)) / (a**2)
          end do
        end do

        ! --- CÁLCULO DE LA INVERSA ESPACIAL (Regla de Cramer Exacta) ---
        ! Usamos el det_local analítico puro para garantizar consistencia de bits.
        ! gamma_inv_c(1,1,i,j) = (g(2,2)*g(3,3) - g(2,3)*g(3,2)) / det_local
        ! gamma_inv_c(1,2,i,j) = (g(1,3)*g(3,2) - g(1,2)*g(3,3)) / det_local
        ! gamma_inv_c(1,3,i,j) = (g(1,2)*g(2,3) - g(1,3)*g(2,2)) / det_local
        ! gamma_inv_c(2,1,i,j) = gamma_inv_c(1,2,i,j)
        ! gamma_inv_c(2,2,i,j) = (g(1,1)*g(3,3) - g(1,3)*g(3,1)) / det_local
        ! gamma_inv_c(2,3,i,j) = (g(1,2)*g(3,1) - g(1,1)*g(3,2)) / det_local
        ! gamma_inv_c(3,1,i,j) = gamma_inv_c(1,3,i,j)
        ! gamma_inv_c(3,2,i,j) = gamma_inv_c(2,3,i,j)
        ! gamma_inv_c(3,3,i,j) = (g(1,1)*g(2,2) - g(1,2)*g(2,1)) / det_local

        ! Raíz del determinante se mantiene pura y analítica
        sqrt_gamma_c(i,j) = sqrt(det_local)
        chris_c(:,:,:,i,j) = chris_local(:,:,:)
        dg_c(:,:,:,i,j)    = dg_local(:,:,:)
        dlna_c(:,i,j)      = dlna_local(:)
      end do
    end do
    !$OMP END PARALLEL DO

    ! ========================================================
    ! 2. MÉTRICA EN LAS INTERFACES X
    ! ========================================================
    !$OMP PARALLEL DO PRIVATE(i, j, a, b, g, det_local) COLLAPSE(2)
    do j = 1, ny
      do i = 1, nx+1
        call calculate_metric(x_face(i-1), y(j), alpha=a, beta=b, gamma=g, det=det_local)

        alpha_f_x(i,j) = a
        beta_f_x(:,i,j) = b(:)
        gamma_f_x(:,:,i,j) = g(:,:)
        sqrt_gamma_f_x(i,j) = sqrt(det_local)
      end do
    end do
    !$OMP END PARALLEL DO

    ! ========================================================
    ! 3. MÉTRICA EN LAS INTERFACES Y
    ! ========================================================
    if (ny > 1) then
      !$OMP PARALLEL DO PRIVATE(i, j, a, b, g, det_local) COLLAPSE(2)
      do j = 1, ny+1
        do i = 1, nx
          call calculate_metric(x(i), y_face(j-1), alpha=a, beta=b, gamma=g, det=det_local)

          alpha_f_y(i,j) = a
          beta_f_y(:,i,j) = b(:)
          gamma_f_y(:,:,i,j) = g(:,:)
          if (is_polar_geometry(geom_type) .and. &
              abs(sin(y_face(j-1))) <= 64.0d0*epsilon(1.0d0)) then
            ! La cara polar colapsa a una línea: su elemento de área es cero.
            ! Se fija exactamente para que el redondeo de sin(pi) no deje un
            ! área espuria en el polo sur.
            sqrt_gamma_f_y(i,j) = 0.0d0
          else
            sqrt_gamma_f_y(i,j) = sqrt(det_local)
          end if
        end do
      end do
      !$OMP END PARALLEL DO
    end if

    ! ========================================================
    ! 4. MÉTRICA EN LAS INTERFACES Z
    ! ========================================================
    if (nz > 1) then
      !$OMP PARALLEL DO PRIVATE(i, j, a, b, g, det_local) COLLAPSE(2)
      do j = 1, ny
        do i = 1, nx
          call calculate_metric(x(i), y(j), alpha=a, beta=b, gamma=g, det=det_local)

          alpha_f_z(i,j) = a
          beta_f_z(:,i,j) = b(:)
          gamma_f_z(:,:,i,j) = g(:,:)
          sqrt_gamma_f_z(i,j) = sqrt(det_local)
        end do
      end do
      !$OMP END PARALLEL DO
    end if

  end subroutine precalculate_metric_cache

  ! Subrutina: initialize_problem
  ! Punto de entrada principal invocado desde grial.f90.
  ! Orquesta la llamada a todas las rutinas de setup en el orden topológico correcto.
  subroutine initialize_problem(parameter_file, check_only, radial_rank, radial_ranks, polar_rank, polar_ranks, &
                                axial_rank, axial_ranks)
    character(len=*), intent(in) :: parameter_file
    logical, intent(in) :: check_only
    integer, intent(in), optional :: radial_rank, radial_ranks, polar_rank, polar_ranks, axial_rank, axial_ranks
    real*8 :: torus_angular, torus_potential_in
    logical :: torus_valid

    ! 1. CONFIGURACIÓN DEL PROBLEMA (Cada rutina define sus propios parámetros y geometría)
    select case(case_id)
    case(1)
      call setup_sod()
      print *, "1. Sod Shock Tube (1D SRHD) selected"
    case(2)
      call setup_strong_shock()
      print *, "2. Blast Wave (1D SRHD) selected"
    case(3)
      call setup_shu_osher()
      print *, "3. Shu-Osher (1D SRHD) selected"
    case(4)
      call setup_kelvin_helmholtz()
      print *, "4. Kelvin-Helmholtz Instability (2D SRHD) selected"
    case(5)
      call setup_axisymmetric_jet()
      print *, "5. Axisymmetric Jet (2D SRHD) selected"
    case(6)
      call setup_convergence_test()
      print *, "6. Convergence Test selected"
      print *, 'Sensor de choques apagado'
    case(7)
      call setup_michel_accretion()
      print *, "7. Michel Accretion (1D GRHD) selected"
    case(8)
      call setup_dust_accretion()
      print *, "8. Dust Accretion (1D GRHD) selected"
    case(9)
      call setup_offaxis_blast()
      print *, "9. Off-axis Blast Wave (2D GRHD) selected"
    case(10)
      call setup_font_daigne_equatorial()
      print *, "10. Font-Daigne Torus (2D Equatorial GRHD) selected"
    case(11)
      call setup_font_daigne_sagital()
      print *, "11. Font-Daigne Torus (2D Sagital GRHD) selected"
    case(12)
      call setup_font_daigne()
      print *, "12. Font-Daigne Torus (3D GRHD) selected"
    case(13)
      call setup_fishbone_moncrief_equatorial()
      print *, '13. Fishbone-Moncrief equatorial (L constante) selected'
    case(14)
      call setup_fishbone_moncrief_sagittal()
      print *, '14. Fishbone-Moncrief sagittal (L constante) selected'
    case(15)
      call setup_fishbone_moncrief()
      print *, '15. Fishbone-Moncrief 3D (L constante) selected'
    case default
      print *, "Invalid selection. Exiting."
      stop
    end select

    ! El preset aporta valores por omision; el archivo .par tiene la ultima palabra.
    call read_parameter_file(parameter_file, .false.)
    call validate_parameters(parameter_file)

    if (present(polar_ranks)) then
      if (case_id == 5 .and. trim(geom_type) == 'Cylindrical') then
        if (polar_ranks > 1 .and. r_min == 0.0d0 .and. mod(polar_ranks,2) /= 0) &
          error stop 'El jet con eje r=0 requiere un numero par de bloques en phi.'
      end if
    end if

    if (present(axial_ranks)) then
      if (axial_ranks > 1) then
        if (case_id == 12 .or. case_id == 15) then
          ! shortcut: P_phi par alinea la media vuelta con un bloque, ampliar si se necesitan repartos impares.
          if (mod(axial_ranks,2) /= 0) error stop 'FD/FM 3D requiere un numero par de rangos en phi al repartir Z.'
        else if (.not. ((case_id == 5 .and. trim(geom_type) == 'Cylindrical' .and. trim(metric_type) == 'Minkowski') .or. &
            (ny == 1 .and. (case_id == 10 .or. case_id == 13 .or. &
             (case_id == 4 .and. trim(geom_type) == 'Cartesian' .and. trim(metric_type) == 'Minkowski'))))) then
          error stop 'El reparto MPI en Z requiere Jet cilindrico, KHI cartesiano o toro FD/FM compatible.'
        end if
      end if
    end if

    ! 2. ASIGNACIÓN DE MÉTRICA
    call set_metric_type()

    if (case_id>=10 .and. case_id<=12) then
      call prepare_font_daigne(fd_inner_radius*bh_mass,fd_pressure_max_radius*bh_mass, &
        torus_angular,torus_potential_in,torus_valid)
      if (.not.torus_valid) error stop 'FD: incompatible radii/spin; no closed torus with the requested pressure maximum'
    else if (case_id>=13 .and. case_id<=15) then
      call prepare_fishbone_moncrief(fm_inner_radius*bh_mass,fm_pressure_max_radius*bh_mass, &
        torus_angular,torus_potential_in,torus_valid)
      if (.not.torus_valid) error stop 'FM: incompatible radii/spin; no closed torus with the requested pressure maximum'
    end if

    ! Inicialización de constantes termodinámicas universales
    g1 = adb_idx / (adb_idx - 1.0d0)

    rho_floor = 1.0d-10
    p_floor   = rho_floor * 1.0d-3
    D_floor   = rho_floor
    tau_floor = p_floor * (g1 - 1.0d0)

    ! 3. ARQUITECTURA NUMÉRICA (Define 'scheme_name' y 'nghost')
    call choose_numerical_architecture()

    call print_parameter_summary(parameter_file)
    if (check_only) then
      print *, 'Archivo de parametros valido; no se inicio la simulacion.'
      return
    end if

    if (present(radial_rank)) then
      if (apply_perturbation) then
        if (perturbation_type /= PERT_DENSITY_MODE .or. perturbation_mode /= 1.0d0 .or. &
            all(case_id /= [10,12,13,15]) .or. nz < 2 .or. abs(z_max-z_min-2.0d0*pi) > 128.0d0*epsilon(pi)) &
          error stop 'grial_mpi admite density_mode m=1 para FD/FM con dominio azimutal completo.'
      end if
      ! Cada ruta escribe sólo los diagnósticos que puede calcular en todo el dominio.
      if (radial_rank == 0 .and. (do_gw_extraction .or. do_mdot_extraction .or. &
          do_numerical_diagnostics .or. mass_monitor_stride > 0)) &
        print *, 'MPI: diagnósticos de reconstrucción, GW y acreción desactivados.'
      do_gw_extraction = .false.
      do_mdot_extraction = .false.
      do_ppi_diagnostics = do_ppi_diagnostics .and. case_id >= 10 .and. case_id <= 15
      do_numerical_diagnostics = .false.
    else
      call system('mkdir -p ' // trim(output_folder) //  '/' // trim(scheme_name))
    end if

    call allocate_and_grid(radial_rank, radial_ranks, polar_rank, polar_ranks, axial_rank, axial_ranks)
    call precalculate_metric_cache()
    call set_initial_conditions()
    call init_wavespeed_solver()

  end subroutine initialize_problem

  ! ===================================================================================
  ! RUTINAS DE CONFIGURACIÓN DE PARÁMETROS (Tiempos, Resoluciones y EoS)
  ! ===================================================================================

  subroutine setup_sod()
    case_name = 'Sod'
    geom_type = 'Cartesian'
    metric_type = 'Minkowski'
    use_shock_sensor = .false.
    do_mdot_extraction = .false.
    do_gw_extraction = .false.

    adb_idx = 1.4d0
    sod_interface = 0.5d0
    sod_rho_left = 1.0d0
    sod_rho_right = 0.125d0
    sod_pressure_left = 1.0d0
    sod_pressure_right = 0.1d0

    nx = 200 ; r_min = 0.0d0 ; r_max = 1.0d0
    ny = 1   ; y_min = 0.0d0 ; y_max = 1.0d0
    nz = 1   ; z_min = 0.0d0 ; z_max = 1.0d0

    final_time = 0.4d0
    CFL = 0.4d0
    save_interval = 0.1d0

    output_prefix = 'Sod'
    output_folder = 'ShockTubes'
  end subroutine setup_sod

  subroutine setup_strong_shock()
    case_name = 'Strong'
    geom_type = 'Cartesian'
    metric_type = 'Minkowski'
    use_shock_sensor = .false.
    do_mdot_extraction = .false.
    do_gw_extraction = .false.

    adb_idx = 5.0d0/3.0d0
    strong_interface = 0.5d0
    strong_rho_left = 1.0d0
    strong_rho_right = 1.0d0
    strong_pressure_left = 1000.0d0
    strong_pressure_right = 0.01d0

    nx = 400 ; r_min = 0.0d0 ; r_max = 1.0d0
    ny = 1   ; y_min = 0.0d0 ; y_max = 1.0d0
    nz = 1   ; z_min = 0.0d0 ; z_max = 1.0d0

    final_time = 0.4d0
    CFL = 0.4d0
    save_interval = 0.1d0

    output_prefix = 'Strong'
    output_folder = 'ShockTubes'
  end subroutine setup_strong_shock

  subroutine setup_shu_osher()
    case_name = 'Shu'
    geom_type = 'Cartesian'
    metric_type = 'Minkowski'
    use_shock_sensor = .false.
    do_mdot_extraction = .false.
    do_gw_extraction = .false.

    adb_idx = 5.0d0/3.0d0
    shu_interface = 0.5d0
    shu_rho_left = 5.0d0
    shu_pressure_left = 50.0d0
    shu_rho_right = 2.0d0
    shu_rho_amplitude = 0.3d0
    shu_wave_number = 50.0d0
    shu_pressure_right = 5.0d0

    nx = 400 ; r_min = 0.0d0 ; r_max = 1.0d0
    ny = 1   ; y_min = 0.0d0 ; y_max = 1.0d0
    nz = 1   ; z_min = 0.0d0 ; z_max = 1.0d0

    final_time = 0.4d0
    CFL = 0.4d0
    save_interval = 0.1d0

    output_prefix = 'Shu'
    output_folder = 'ShockTubes'
  end subroutine setup_shu_osher

  subroutine setup_kelvin_helmholtz()
    case_name = 'KHI'
    geom_type = 'Cartesian'
    metric_type = 'Minkowski'
    use_shock_sensor = .false.
    do_mdot_extraction = .false.
    do_gw_extraction = .false.

    adb_idx = 5.0d0 / 3.0d0 ! Gamma = 5/3 (Monoatómico estándar para astrofísica)
    khi_half_width = 0.25d0
    khi_rho_inner = 2.0d0
    khi_rho_outer = 1.0d0
    khi_vx_inner = 0.5d0
    khi_vx_outer = -0.5d0
    khi_pressure = 2.5d0
    khi_perturbation_amplitude = 0.01d0
    khi_perturbation_wave_number = 10.0d0
    khi_perturbation_width = 0.05d0

    nx = 400 ; r_min = -0.5d0 ; r_max = 0.5d0
    ny = 1   ; y_min = 0.0d0  ; y_max = 1.0d0
    nz = 400 ; z_min = -0.5d0 ; z_max = 0.5d0

    final_time = 3.0d0
    CFL = 0.25d0       ! CFL conservador para domar inestabilidades cruzadas
    save_interval = 0.1d0

    output_prefix = 'KHI'
    output_folder = 'KelvinHelmholtz'
  end subroutine setup_kelvin_helmholtz

  subroutine setup_axisymmetric_jet()
    case_name = 'Jet'
    geom_type = 'Cylindrical'
    metric_type = 'Minkowski'
    use_shock_sensor = .true.
    do_mdot_extraction = .false.
    do_gw_extraction = .false.

    adb_idx = 5.0d0 / 3.0d0
    jet_ambient_density = 10.0d0
    jet_ambient_pressure = 0.01d0
    jet_ambient_velocity = 0.0d0
    jet_nozzle_radius = 1.0d0
    jet_nozzle_length = 1.0d0
    jet_density = 0.1d0
    jet_pressure = 0.01d0
    jet_velocity = 0.99d0

    ! Dominio de Del Zanna (Astrofísica Clásica)
    nx = 320 ; r_min = 0.0d0 ; r_max = 16.0d0
    ! Una sola celda azimutal centrada en phi=pi/2: el VTK queda en el plano Y-Z.
    ny = 1   ; y_min = 0.0d0 ; y_max = pi
    nz = 800 ; z_min = 0.0d0 ; z_max = 40.0d0

    final_time = 120.0d0
    CFL = 0.25d0
    save_interval = 1.0d0

    output_prefix = 'JET'
    output_folder = 'AxisymmetricJet_extreme'
  end subroutine setup_axisymmetric_jet

  subroutine setup_convergence_test()
    case_name = 'Conv'
    geom_type = 'Cartesian'
    metric_type = 'Minkowski'
    use_shock_sensor = .false.
    do_mdot_extraction = .false.
    do_gw_extraction = .false.

    adb_idx = 4.0d0 / 3.0d0
    advected_wave_density = 1.0d0
    advected_wave_amplitude = 0.1d0
    advected_wave_speed = 0.5d0
    advected_wave_pressure = 1.0d0
    advected_wave_number = 2.0d0

    nx = 2048 ; r_min = 0.0d0 ; r_max = 1.0d0
    ny = 1    ; y_min = 0.0d0 ; y_max = 1.0d0
    nz = 1    ; z_min = 0.0d0 ; z_max = 1.0d0

    final_time = 0.7d0
    CFL = 0.10d0
    save_interval = 0.1d0

    output_prefix = 'Conv'
    output_folder = 'ConvergenceTest_N2048'
  end subroutine setup_convergence_test

  subroutine setup_michel_accretion()
    case_name = 'MichelA'
    geom_type = 'Spherical'
    metric_type = 'Eddington-Finkelstein'
    use_shock_sensor = .false.
    do_mdot_extraction = .true.
    do_gw_extraction = .false.

    adb_idx = 4.0d0 / 3.0d0 ! Fluido dominado por radiación
    bh_mass = 1.0d0
    michel_critical_radius = 100.0d0
    michel_critical_density = 0.1d0

    nx = 400 ; r_min = 1.01d0 ; r_max = 51.0d0
    ny = 1   ; y_min = 0.0d0 ; y_max = pi
    nz = 200 ; z_min = 0.0d0 ; z_max = 2.0d0 * pi

    ! Activa esto cuando quieras máxima resolución cerca del horizonte
    ! use_log_r = .true.

    final_time = 500.0d0
    CFL = 0.5d0
    save_interval = 1.0d0

    output_prefix = 'MA'
    output_folder = 'Michel_test_2D'
  end subroutine setup_michel_accretion

  subroutine setup_dust_accretion()
    case_name = 'Dust'
    geom_type = 'Spherical'
    metric_type = 'Eddington-Finkelstein'
    use_shock_sensor = .true.
    do_mdot_extraction = .true.
    do_gw_extraction = .false.

    adb_idx = 4.0d0 / 3.0d0
    bh_mass = 1.0d0
    dust_accretion_constant = -0.5d0

    nx = 500 ; r_min = 1.0d0 ; r_max = 51.0d0
    ny = 1   ; y_min = 0.0d0 ; y_max = pi
    nz = 4   ; z_min = 0.0d0 ; z_max = 2.0d0 * pi

    final_time = 500.0d0
    CFL = 0.5d0
    save_interval = 50.0d0

    output_prefix = 'D'
    output_folder = 'Dust2D'
  end subroutine setup_dust_accretion

  subroutine setup_offaxis_blast()
    case_name = 'OffAxis'
    geom_type = 'Spherical'
    metric_type = 'Eddington-Finkelstein'
    use_shock_sensor = .true.
    do_mdot_extraction = .false.
    do_gw_extraction = .true.

    adb_idx = 4.0d0 / 3.0d0
    bh_mass = 1.0d0
    offaxis_radial_center = 15.0d0
    offaxis_phi_center = pi
    offaxis_width = 1.5d0
    offaxis_background_density = 0.1d0
    offaxis_background_pressure = 0.1d0
    offaxis_density_amplitude = 1.0d0
    offaxis_pressure_amplitude = 1.0d0

    nx = 400 ; r_min = 1.0d0 ; r_max = 121.0d0
    ny = 1   ; y_min = 0.0d0 ; y_max = pi
    nz = 200 ; z_min = 0.0d0 ; z_max = 2.0d0*pi

    final_time = 2000.0d0
    CFL = 0.4d0
    save_interval = 25.0d0

    output_prefix = 'OR'
    output_folder = 'OffAxis'
  end subroutine setup_offaxis_blast

  subroutine setup_font_daigne_equatorial()
    case_name = 'FontDaigneEqu'
    geom_type = 'Spheroidal'
    metric_type = 'Kerr-Schild'
    use_shock_sensor = .false.
    ! do_mdot_extraction = .true.
    ! do_gw_extraction = .true.
    do_ppi_diagnostics = .true.
    use_log_r = .true.

    adb_idx = 4.0d0 / 3.0d0
    bh_mass = 1.0d0
    a_spin = 0.9d0
    fd_inner_radius = 6.25d0
    fd_pressure_max_radius = 9.25d0
    fd_polytropic_constant = 0.0015d0

    ! Caso original Ecuatorial (1D/2D en phi)
    nx = 400 ; r_min = 1.2d0 ; r_max = 40.0d0
    ny = 1   ; y_min = 0     ; y_max = pi     ! Fijo en el ecuador
    nz = 200 ; z_min = 0.0d0 ; z_max = 2.0d0*pi

    final_time = 1000.0d0
    CFL = 0.4d0
    save_interval = 10.0d0

    output_prefix = 'FD_KS_a0.9d0'
    output_folder = 'FD_KS_a0.9d0_data'
  end subroutine setup_font_daigne_equatorial

  subroutine setup_font_daigne_sagital()
    case_name = 'FontDaigneSag'
    geom_type = 'Spherical'
    metric_type = 'Eddington-Finkelstein'
    use_shock_sensor = .true.
    do_mdot_extraction = .true.
    do_gw_extraction = .true.
    use_log_r = .true.

    adb_idx = 4.0d0 / 3.0d0
    bh_mass = 1.0d0
    fd_inner_radius = 6.25d0
    fd_pressure_max_radius = 9.25d0
    fd_polytropic_constant = 0.0015d0

    nx = 400 ; r_min = 2.0d0 ; r_max = 200.0d0
    ny = 200 ; y_min = 0.0d0 ; y_max = pi      ! De Polo a Polo
    nz = 1   ; z_min = 0.0d0 ; z_max = 2.0d0 * pi ! Simetría Azimutal

    final_time = 0.0d0
    CFL = 0.4d0
    save_interval = 1.0d0

    output_prefix = 'FD_Sag'
    output_folder = 'FontDaigne_Sagital'
  end subroutine setup_font_daigne_sagital

  subroutine setup_font_daigne()
    case_name = 'FontDaigne3D'
    geom_type = 'Spherical'
    metric_type = 'Eddington-Finkelstein'
    use_shock_sensor = .true.
    do_mdot_extraction = .true.
    do_gw_extraction = .true.
    do_ppi_diagnostics = .true.
    ! use_log_r = .true.

    adb_idx = 4.0d0 / 3.0d0
    bh_mass = 1.0d0
    fd_inner_radius = 6.0d0
    fd_pressure_max_radius = 12.0d0
    fd_polytropic_constant = 0.015d0

    nx = 100 ; r_min = 1.0d0 ; r_max = 121.0d0
    ny = 100 ; y_min = 0.0d0 ; y_max = pi
    nz = 100 ; z_min = 0.0d0 ; z_max = 2.0d0 * pi

    final_time = 35.0d0
    CFL = 0.4d0
    save_interval = 1.0d0

    output_prefix = 'FD_3D'
    output_folder = 'FontDaigne_3D'
  end subroutine setup_font_daigne

  subroutine setup_fishbone_moncrief_equatorial()
    call setup_font_daigne_equatorial()
    case_name='FishMoncEqu'
    fm_inner_radius=8.0d0;fm_pressure_max_radius=12.0d0;fm_polytropic_constant=0.0015d0
    output_prefix='FM_Equ';output_folder='FishboneMoncrief_Equatorial'
  end subroutine setup_fishbone_moncrief_equatorial

  subroutine setup_fishbone_moncrief_sagittal()
    call setup_font_daigne_sagital()
    case_name='FishMoncSag'
    fm_inner_radius=8.0d0;fm_pressure_max_radius=12.0d0;fm_polytropic_constant=0.0015d0
    output_prefix='FM_Sag';output_folder='FishboneMoncrief_Sagittal'
  end subroutine setup_fishbone_moncrief_sagittal

  subroutine setup_fishbone_moncrief()
    call setup_font_daigne()
    case_name='FishMonc3D'
    fm_inner_radius=8.0d0;fm_pressure_max_radius=12.0d0;fm_polytropic_constant=0.0015d0
    output_prefix='FM_3D';output_folder='FishboneMoncrief_3D'
  end subroutine setup_fishbone_moncrief


end module initialization
