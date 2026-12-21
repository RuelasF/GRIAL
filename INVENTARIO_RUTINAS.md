# Rutinas de GRIAL hidrodinámico

Las tablas enlazan los procedimientos de cada módulo y programa con su archivo fuente. El número indica la línea de declaración en esta versión.

## variables — Estado compartido, índices y contadores

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `count_numerical_event` | Subrutina | Contadores y reconocimiento de la geometría | [variables.f90, L311](variables.f90#L311) |
| `record_numerical_change` | Subrutina | Contadores y reconocimiento de la geometría | [variables.f90, L322](variables.f90#L322) |
| `radius_to_x` | Función | Radio físico a coordenada de malla | [variables.f90, L333](variables.f90#L333) |
| `radius_from_x` | Función | Coordenada de malla a radio físico | [variables.f90, L339](variables.f90#L339) |
| `radial_jacobian_at` | Función | Jacobiano radial dr/dx | [variables.f90, L345](variables.f90#L345) |
| `is_polar_geometry` | Función | Contadores y reconocimiento de la geometría | [variables.f90, L351](variables.f90#L351) |

## parameters — Lectura y validación del archivo de parámetros

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `read_parameter_header` | Subrutina | Lectura, validación y resumen | [parameters.f90, L27](parameters.f90#L27) |
| `read_parameter_file` | Subrutina | Lectura, validación y resumen | [parameters.f90, L95](parameters.f90#L95) |
| `validate_parameters` | Subrutina | Lectura, validación y resumen | [parameters.f90, L387](parameters.f90#L387) |
| `validate_initial_parameters` | Subrutina | Lectura, validación y resumen | [parameters.f90, L533](parameters.f90#L533) |
| `initial_parameters_are_finite` | Función | Lectura, validación y resumen | [parameters.f90, L653](parameters.f90#L653) |
| `print_parameter_summary` | Subrutina | Lectura, validación y resumen | [parameters.f90, L688](parameters.f90#L688) |
| `print_initial_parameter_summary` | Subrutina | Lectura, validación y resumen | [parameters.f90, L716](parameters.f90#L716) |
| `register_key` | Subrutina | Claves y aplicabilidad | [parameters.f90, L761](parameters.f90#L761) |
| `is_restart_control` | Función | Claves y aplicabilidad | [parameters.f90, L784](parameters.f90#L784) |
| `is_initial_condition_key` | Función | Claves y aplicabilidad | [parameters.f90, L805](parameters.f90#L805) |
| `initial_parameter_applies` | Función | Claves y aplicabilidad | [parameters.f90, L824](parameters.f90#L824) |
| `parse_integer_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L857](parameters.f90#L857) |
| `parse_real_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L869](parameters.f90#L869) |
| `parse_pi_coefficient` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L881](parameters.f90#L881) |
| `parse_logical_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L911](parameters.f90#L911) |
| `parse_string_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L930](parameters.f90#L930) |
| `parse_problem` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L959](parameters.f90#L959) |
| `parse_metric` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1012](parameters.f90#L1012) |
| `parse_geometry` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1032](parameters.f90#L1032) |
| `parse_vtk_mapping` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1054](parameters.f90#L1054) |
| `parse_reconstruction` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1071](parameters.f90#L1071) |
| `parse_riemann_solver` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1089](parameters.f90#L1089) |
| `parse_tvd_limiter` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1103](parameters.f90#L1103) |
| `parse_perturbation` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1119](parameters.f90#L1119) |
| `problem_label` | Función | Etiquetas y errores | [parameters.f90, L1136](parameters.f90#L1136) |
| `lowercase` | Función | Etiquetas y errores | [parameters.f90, L1161](parameters.f90#L1161) |
| `parameter_error` | Subrutina | Etiquetas y errores | [parameters.f90, L1176](parameters.f90#L1176) |

## initialization — Configuración de cada problema y construcción de la malla

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `choose_numerical_architecture` | Subrutina | Esquema y malla | [initialization.f90, L23](initialization.f90#L23) |
| `allocate_and_grid` | Subrutina | Esquema y malla | [initialization.f90, L89](initialization.f90#L89) |
| `precalculate_metric_cache` | Subrutina | Geometría precalculada | [initialization.f90, L308](initialization.f90#L308) |
| `initialize_problem` | Subrutina | Selección e inicialización | [initialization.f90, L429](initialization.f90#L429) |
| `setup_sod` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L573](initialization.f90#L573) |
| `setup_strong_shock` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L600](initialization.f90#L600) |
| `setup_shu_osher` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L627](initialization.f90#L627) |
| `setup_kelvin_helmholtz` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L656](initialization.f90#L656) |
| `setup_axisymmetric_jet` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L687](initialization.f90#L687) |
| `setup_convergence_test` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L719](initialization.f90#L719) |
| `setup_michel_accretion` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L746](initialization.f90#L746) |
| `setup_dust_accretion` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L774](initialization.f90#L774) |
| `setup_offaxis_blast` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L798](initialization.f90#L798) |
| `setup_font_daigne_equatorial` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L828](initialization.f90#L828) |
| `setup_font_daigne_sagital` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L858](initialization.f90#L858) |
| `setup_font_daigne` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L885](initialization.f90#L885) |
| `setup_fishbone_moncrief_equatorial` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L913](initialization.f90#L913) |
| `setup_fishbone_moncrief_sagittal` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L920](initialization.f90#L920) |
| `setup_fishbone_moncrief` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L927](initialization.f90#L927) |

## metrics — Geometría del espacio-tiempo fijo

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `i_metric` | Interfaz abstracta | Contratos de las rutinas seleccionadas por puntero | [metrics.f90, L32](metrics.f90#L32) |
| `i_christoffel` | Interfaz abstracta | Contratos de las rutinas seleccionadas por puntero | [metrics.f90, L39](metrics.f90#L39) |
| `i_metric_derivs` | Interfaz abstracta | Contratos de las rutinas seleccionadas por puntero | [metrics.f90, L45](metrics.f90#L45) |
| `event_horizon_radius` | Función | Horizonte y selección de métrica | [metrics.f90, L66](metrics.f90#L66) |
| `set_metric_type` | Subrutina | Horizonte y selección de métrica | [metrics.f90, L94](metrics.f90#L94) |
| `metric_minkowski` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L209](metrics.f90#L209) |
| `christoffel_minkowski` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L241](metrics.f90#L241) |
| `metric_derivs_minkowski` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L250](metrics.f90#L250) |
| `metric_minkowski_spherical_phys` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L265](metrics.f90#L265) |
| `metric_derivs_minkowski_spherical_phys` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L297](metrics.f90#L297) |
| `christoffel_minkowski_spherical_phys` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L313](metrics.f90#L313) |
| `metric_minkowski_spherical_log` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L338](metrics.f90#L338) |
| `metric_derivs_minkowski_spherical_log` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L375](metrics.f90#L375) |
| `christoffel_minkowski_spherical_log` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L400](metrics.f90#L400) |
| `metric_cylindrical` | Subrutina | Geometría cilíndrica | [metrics.f90, L434](metrics.f90#L434) |
| `christoffel_cylindrical` | Subrutina | Geometría cilíndrica | [metrics.f90, L467](metrics.f90#L467) |
| `metric_derivs_cylindrical` | Subrutina | Geometría cilíndrica | [metrics.f90, L484](metrics.f90#L484) |
| `metric_ef_phys` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L507](metrics.f90#L507) |
| `christoffel_ef_phys` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L568](metrics.f90#L568) |
| `metric_derivs_ef_phys` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L605](metrics.f90#L605) |
| `metric_ef_log` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L627](metrics.f90#L627) |
| `christoffel_ef_log` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L688](metrics.f90#L688) |
| `metric_derivs_ef_log` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L732](metrics.f90#L732) |
| `metric_ks_phys` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L774](metrics.f90#L774) |
| `metric_derivs_ks_phys` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L865](metrics.f90#L865) |
| `christoffel_ks_phys` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L947](metrics.f90#L947) |
| `metric_ks_log` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L1019](metrics.f90#L1019) |
| `metric_derivs_ks_log` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L1113](metrics.f90#L1113) |
| `christoffel_ks_log` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L1209](metrics.f90#L1209) |
| `calculate_stress_energy_tensor` | Subrutina | Tensor de energía-momento del fluido | [metrics.f90, L1274](metrics.f90#L1274) |

## conditions — Datos iniciales, perturbaciones y fronteras

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `set_initial_conditions` | Subrutina | Llenado de los campos iniciales | [conditions.f90, L27](conditions.f90#L27) |
| `prepare_case_boundary_data` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L220](conditions.f90#L220) |
| `cache_michel_injector` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L232](conditions.f90#L232) |
| `evaluate_dust_accretion_state` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L252](conditions.f90#L252) |
| `setup_michel_accretion_initial` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L282](conditions.f90#L282) |
| `michel_inflow_speed` | Función | Fronteras de acreción y solución de Michel | [conditions.f90, L342](conditions.f90#L342) |
| `michel_bernoulli_residual` | Función | Fronteras de acreción y solución de Michel | [conditions.f90, L413](conditions.f90#L413) |
| `setup_font_daigne_initial` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L424](conditions.f90#L424) |
| `setup_stationary_torus_initial` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L431](conditions.f90#L431) |
| `prepare_font_daigne` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L496](conditions.f90#L496) |
| `evaluate_font_daigne_state` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L566](conditions.f90#L566) |
| `prepare_fishbone_moncrief` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L626](conditions.f90#L626) |
| `fishbone_moncrief_orbit` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L658](conditions.f90#L658) |
| `evaluate_fishbone_moncrief_state` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L679](conditions.f90#L679) |
| `torus_metric_components` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L706](conditions.f90#L706) |
| `set_reproducible_random_seed` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L716](conditions.f90#L716) |
| `inject_pressure_noise` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L734](conditions.f90#L734) |
| `inject_density_mode` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L818](conditions.f90#L818) |
| `inject_density_noise` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L865](conditions.f90#L865) |
| `set_boundary_conditions` | Subrutina | Fronteras físicas | [conditions.f90, L908](conditions.f90#L908) |

## equations — Hidrodinámica relativista por celda

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `prim_to_cons` | Subrutina | Variables primitivas y conservadas | [equations.f90, L30](equations.f90#L30) |
| `cons_to_prim` | Subrutina | Variables primitivas y conservadas | [equations.f90, L95](equations.f90#L95) |
| `eval_v_and_dv` | Subrutina | Recuperación de primitivas por búsqueda de raíz | [equations.f90, L229](equations.f90#L229) |
| `eval_residual` | Subrutina | Recuperación de primitivas por búsqueda de raíz | [equations.f90, L240](equations.f90#L240) |
| `root_safe_newton` | Función | Recuperación de primitivas por búsqueda de raíz | [equations.f90, L270](equations.f90#L270) |
| `root_brent` | Función | Recuperación de primitivas por búsqueda de raíz | [equations.f90, L365](equations.f90#L365) |
| `calc_fluxes` | Subrutina | Flujos físicos y fuentes geométricas | [equations.f90, L458](equations.f90#L458) |
| `calc_sources` | Subrutina | Flujos físicos y fuentes geométricas | [equations.f90, L533](equations.f90#L533) |

## reconstruction — Estados izquierdo y derecho en las caras

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `minmod_2` | Función | Limitadores e interpolantes | [reconstruction.f90, L28](reconstruction.f90#L28) |
| `minmod_3` | Función | Limitadores e interpolantes | [reconstruction.f90, L34](reconstruction.f90#L34) |
| `minmod_4` | Función | Limitadores e interpolantes | [reconstruction.f90, L40](reconstruction.f90#L40) |
| `weno3_interface` | Función | Limitadores e interpolantes | [reconstruction.f90, L141](reconstruction.f90#L141) |
| `weno5_interface` | Función | Limitadores e interpolantes | [reconstruction.f90, L187](reconstruction.f90#L187) |
| `mp5_interface` | Función | Limitadores e interpolantes | [reconstruction.f90, L222](reconstruction.f90#L222) |
| `tvd_slope` | Función | Limitadores e interpolantes | [reconstruction.f90, L259](reconstruction.f90#L259) |
| `reconstruct_face_state` | Subrutina | Reconstrucción de una cara o una línea | [reconstruction.f90, L285](reconstruction.f90#L285) |
| `reconstruct_1d_core` | Subrutina | Reconstrucción de una cara o una línea | [reconstruction.f90, L380](reconstruction.f90#L380) |
| `audit_reconstruction_strip` | Subrutina | Contabilidad del sensor y los pisos | [reconstruction.f90, L743](reconstruction.f90#L743) |

## fluxes — Problema de Riemann en una cara

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `init_wavespeed_solver` | Subrutina | Selección y conversión | [fluxes.f90, L28](fluxes.f90#L28) |
| `calc_wavespeeds` | Subrutina | Selección y conversión | [fluxes.f90, L36](fluxes.f90#L36) |
| `resolve_riemann_problem` | Subrutina | Selección y conversión | [fluxes.f90, L53](fluxes.f90#L53) |
| `prim_to_cons_face` | Subrutina | Selección y conversión | [fluxes.f90, L74](fluxes.f90#L74) |
| `calc_hlle_fluxes` | Subrutina | HLLE, HLLC y retorno a HLLE | [fluxes.f90, L123](fluxes.f90#L123) |
| `calc_hllc_fluxes` | Subrutina | HLLE, HLLC y retorno a HLLE | [fluxes.f90, L172](fluxes.f90#L172) |
| `hllc_fallback_flux` | Subrutina | HLLE, HLLC y retorno a HLLE | [fluxes.f90, L399](fluxes.f90#L399) |
| `build_face_orthonormal_frame` | Subrutina | Marco ortonormal y admisibilidad | [fluxes.f90, L410](fluxes.f90#L410) |
| `metric_dot` | Función | Marco ortonormal y admisibilidad | [fluxes.f90, L484](fluxes.f90#L484) |
| `primitives_to_local_frame` | Subrutina | Marco ortonormal y admisibilidad | [fluxes.f90, L498](fluxes.f90#L498) |
| `calc_srhd_local_state` | Subrutina | Marco ortonormal y admisibilidad | [fluxes.f90, L517](fluxes.f90#L517) |
| `conservative_state_is_admissible` | Función | Marco ortonormal y admisibilidad | [fluxes.f90, L579](fluxes.f90#L579) |
| `local_flux_to_coordinate` | Subrutina | Marco ortonormal y admisibilidad | [fluxes.f90, L604](fluxes.f90#L604) |
| `calc_hlld_fluxes` | Subrutina | Esqueleto reservado que detiene la ejecución si se invoca | [fluxes.f90, L641](fluxes.f90#L641) |
| `calc_wavespeeds_srhd` | Subrutina | Velocidades características | [fluxes.f90, L677](fluxes.f90#L677) |
| `calc_wavespeeds_grhd` | Subrutina | Velocidades características | [fluxes.f90, L732](fluxes.f90#L732) |

## evolution — Operador espacial y paso de tiempo

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `calc_rhs` | Interfaz genérica | Ensamblaje de la derivada temporal | [evolution.f90, L22](evolution.f90#L22) |
| `calc_rhs_cpu` | Subrutina | Ensamblaje de la derivada temporal | [evolution.f90, L35](evolution.f90#L35) |
| `advance_rk_stage` | Subrutina | Actualiza conservativas y recupera primitivas en una etapa SSP-RK3 | [evolution.f90, L211](evolution.f90#L211) |
| `update_adaptive_dt` | Subrutina | Condición CFL | [evolution.f90, L248](evolution.f90#L248) |

## output — Archivos, reinicio y observables

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `initialize_radial_mass_output` | Subrutina | Balance radial y contadores numéricos | [output.f90, L46](output.f90#L46) |
| `accumulate_radial_mass_budget` | Subrutina | Balance radial y contadores numéricos | [output.f90, L63](output.f90#L63) |
| `write_radial_mass_budget` | Subrutina | Balance radial y contadores numéricos | [output.f90, L69](output.f90#L69) |
| `initialize_numerical_output` | Subrutina | Balance radial y contadores numéricos | [output.f90, L82](output.f90#L82) |
| `write_numerical_diagnostics` | Subrutina | Balance radial y contadores numéricos | [output.f90, L99](output.f90#L99) |
| `initialize_text_file` | Subrutina | Archivos de texto y manifiesto | [output.f90, L111](output.f90#L111) |
| `write_run_manifest` | Subrutina | Archivos de texto y manifiesto | [output.f90, L126](output.f90#L126) |
| `initialize_auxiliary_output` | Subrutina | Archivos de texto y manifiesto | [output.f90, L192](output.f90#L192) |
| `save_vtk_data` | Subrutina | Escritura VTK | [output.f90, L237](output.f90#L237) |
| `save_vtk_polar_unstructured` | Subrutina | Escritura VTK | [output.f90, L352](output.f90#L352) |
| `write_vtk_cell_data` | Subrutina | Escritura VTK | [output.f90, L475](output.f90#L475) |
| `save_vtk_at_time` | Subrutina | Escritura VTK | [output.f90, L533](output.f90#L533) |
| `save_checkpoint` | Subrutina | Checkpoint y reinicio | [output.f90, L552](output.f90#L552) |
| `read_checkpoint_metadata` | Subrutina | Checkpoint y reinicio | [output.f90, L618](output.f90#L618) |
| `read_checkpoint_state` | Subrutina | Checkpoint y reinicio | [output.f90, L702](output.f90#L702) |
| `write_checkpoint_initial_parameters` | Subrutina | Checkpoint y reinicio | [output.f90, L732](output.f90#L732) |
| `read_checkpoint_initial_parameters` | Subrutina | Checkpoint y reinicio | [output.f90, L766](output.f90#L766) |
| `write_initial_parameters_manifest` | Subrutina | Manifiesto de condiciones iniciales | [output.f90, L801](output.f90#L801) |
| `manifest_real` | Subrutina | Manifiesto de condiciones iniciales | [output.f90, L879](output.f90#L879) |
| `kerr_schild_spheroidal_position` | Subrutina | Coordenadas para visualización y extracción | [output.f90, L891](output.f90#L891) |
| `vtk_polar_position` | Subrutina | Coordenadas para visualización y extracción | [output.f90, L919](output.f90#L919) |
| `gw_cartesian_kinematics` | Subrutina | Diagnóstico cuadrupolar de la materia | [output.f90, L945](output.f90#L945) |
| `finn_evans_cell_stress` | Subrutina | Diagnóstico cuadrupolar de la materia | [output.f90, L992](output.f90#L992) |
| `calc_gw_strain` | Subrutina | Diagnóstico cuadrupolar de la materia | [output.f90, L1007](output.f90#L1007) |
| `calc_m_dot` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1101](output.f90#L1101) |
| `calc_ppi_modes` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1145](output.f90#L1145) |
| `accumulate_ppi_modes` | Subrutina | Masa y coeficientes de Fourier de las celdas interiores | [output.f90, L1164](output.f90#L1164) |
| `ppi_mode_values` | Subrutina | Amplitudes normalizadas y fases a partir de coeficientes globales | [output.f90, L1196](output.f90#L1196) |
| `calc_global_diagnostics` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1219](output.f90#L1219) |
| `accumulate_global_diagnostics` | Subrutina | Sumas, extremos y conteos de las celdas interiores | [output.f90, L1238](output.f90#L1238) |
| `calc_khi_diagnostics` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1310](output.f90#L1310) |
| `write_perturbation_event` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1349](output.f90#L1349) |
| `calc_convergence_norms` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1365](output.f90#L1365) |

## grial — Programa principal e integración SSP-RK3

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `grial` | Programa | Control de la simulación | [grial.f90, L9](grial.f90#L9) |
| `wall_time_seconds` | Función | Tiempo de reloj | [grial.f90, L396](grial.f90#L396) |

## Malla radial

En coordenadas esféricas o esferoidales, `logarithmic_r = true` usa
una malla uniforme en `x = log(r + r_shift)`. El desplazamiento se
expresa en las mismas unidades que `r_min` y `r_max`. Por ejemplo,
`r_shift = 5.0` equivale a 5M cuando `bh_mass = 1.0`. Su valor
predeterminado es cero, que recupera el logaritmo original.
Para usar una malla lineal, elige `logarithmic_r = false`.

Los checkpoints seriales V10 guardan el desplazamiento positivo
y lo restauran al reiniciar. Con desplazamiento cero se escribe V7.

## grial_mpi — Reparto radial, polar y en Z

`make ARCH_FLAGS='' grial_mpi` construye el ejecutable opcional con `mpifort`.
Ejecutar en un directorio nuevo para preservar los archivos de corridas anteriores.

```bash
cd /home/ruelas/Codigo/GRIAL-mpi-desde-cpu
make ARCH_FLAGS='' grial_mpi
mkdir /tmp/grial-revision-fd-theta
cd /tmp/grial-revision-fd-theta
OMP_NUM_THREADS=1 mpirun --oversubscribe --bind-to none -np 8 /home/ruelas/Codigo/GRIAL-mpi-desde-cpu/grial_mpi /home/ruelas/Codigo/GRIAL-mpi-desde-cpu/controles/fd_3d_a09.par 2 4
```

Los argumentos después del archivo son `rangos_x rangos_y [rangos_z]`.
Su producto debe igualar el número de procesos. La invocación con
sólo el archivo elige reparto radial. Las dimensiones globales se dividen
exactamente entre los números de bloques correspondientes. Cada bloque
tiene al menos `nghost` celdas en X y `max(2,nghost)` en los ejes
Y y Z que se repartan. El ejemplo reparte una malla 48 × 24 × 16 en
bloques 24 × 6 × 16. El KHI cartesiano y los toros ecuatoriales
admiten reparto en X y Z con `ny=1`. En el Jet cilíndrico, los ejes
son `r, phi, z` y se pueden repartir los tres. El Jet conserva la
tobera y la salida en los extremos físicos de Z. Con Y activo, el
dominio azimutal cubre 2π y es periódico. En r=0, las celdas fantasma
toman el estado de phi+π con el signo radial de la velocidad invertido.
Si se reparte phi con r=0 en el dominio, el número de bloques en Y
debe ser par. El primer y último bloque en Z son periódicos para
KHI cartesiano y para los toros FD y FM ecuatoriales.
Los toros 3D admiten reparto en `r, theta, phi`. Con `2 2 2`, ocho
rangos dividen una malla 64³ en bloques 32³. Si se divide `phi`,
el número de bloques azimutales debe ser par.

Cada etapa de SSP-RK3 intercambia las capas de primitivas de las caras
que tienen vecino MPI. Por defecto, las caras de los ejes repartidos
se intercambian con `MPI_Irecv` y `MPI_Isend` y una sola espera
con `MPI_Waitall` por etapa, antes de las fronteras y del RHS.
`GRIAL_HALO_MODE=blocking` usa `MPI_Sendrecv` para las caras.
Los cruces de eje y polo usan `MPI_Sendrecv` en ambos modos.
El rango 0 lee la variable,
comunica la elección al resto y la registra al arrancar.
Los polos físicos de los toros 3D conservan
el desplazamiento azimutal de media vuelta y la inversión de
`v^theta`. Con `phi` repartido, el rango opuesto aporta las celdas
fantasma del polo. El sensor MP5 reconoce los bordes del dominio por el
índice global de la cara. Cada rango calcula su paso causal y una
reducción inicial toma el menor. Si los máximos direccionales
caen en bloques distintos, ese paso puede diferir del de un proceso.

Se acepta arranque en frío y reinicio. Para toros FD/FM de azimut
completo, `perturbation = density_mode` y `perturbation_mode = 1`
activan la perturbación coherente de densidad y presión isentrópica.
La inyección se aplica una vez al iniciar el primer paso cuyo tiempo
alcanza `perturbation_time`. Se usa `perturbation_amplitude` y el
corte de densidad del 5 % del máximo global.

El archivo `grial_rank<N>.bin` comienza con cuatro enteros nativos
`x_offset, nx, ny, nz`. Si se reparte Y o Z, se agrega el desplazamiento
correspondiente `y_offset` o `z_offset` antes de los datos. Los desplazamientos cuentan
celdas desde cero y las dimensiones son locales. Siguen las
conservadas y las primitivas FP64 de las celdas físicas en orden
Fortran.

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `grial_mpi` | Programa | Arranque, vecinos, CFL, SSP-RK3 y archivo por rango | [grial_mpi.f90, L1](grial_mpi.f90#L1) |
| `synchronize_conservatives` | Subrutina | Convierte primitivas a conservadas al arrancar o tras inyectar | [grial_mpi.f90, L286](grial_mpi.f90#L286) |
| `apply_mpi_density_mode` | Subrutina | Reduce el pico de densidad, inyecta el modo y registra el evento | [grial_mpi.f90, L300](grial_mpi.f90#L300) |
| `invalid_layout` | Subrutina | Rechazo del reparto o modo de halos solicitado | [grial_mpi.f90, L313](grial_mpi.f90#L313) |
| `exchange_face_halos_nonblocking` | Subrutina | Intercambio de caras X, Y y Z con espera común | [grial_mpi.f90, L323](grial_mpi.f90#L323) |
| `exchange_radial_halos` | Subrutina | Intercambio de primitivas con vecinos radiales | [grial_mpi.f90, L399](grial_mpi.f90#L399) |
| `exchange_jet_axis_halos` | Subrutina | Cruce del eje del jet cilíndrico con el rango a media vuelta en phi | [grial_mpi.f90, L411](grial_mpi.f90#L411) |
| `exchange_polar_halos` | Subrutina | Intercambio de primitivas con vecinos en Y | [grial_mpi.f90, L420](grial_mpi.f90#L420) |
| `exchange_pole_halos` | Subrutina | Cruce de ambos polos con el rango a media vuelta en phi | [grial_mpi.f90, L433](grial_mpi.f90#L433) |
| `exchange_axial_halos` | Subrutina | Intercambio de primitivas con vecinos en Z | [grial_mpi.f90, L452](grial_mpi.f90#L452) |

## checkpoint_mpi — Guardado y reinicio por rango

`GRIAL_CHECKPOINT_PERIODIC=1` activa el guardado según el
`checkpoint_interval` del archivo de parámetros. `GRIAL_STOP_FILE`
indica la ruta al aviso de walltime que crea el lanzador.
El rango 0 consulta esa ruta al terminar el primer paso, cada
32 pasos y al alcanzar el tiempo final. Ambos disparadores
guardan tras las tres etapas SSP-RK3. Si coinciden, se escribe
una sola generación. El checkpoint contiene los campos del
cierre por walltime.

En `output_folder/checkpoint_step_<paso>/` se guarda un
`rank_<rango>.bin` de formato binario nativo por rango. La
cabecera contiene la versión, rango, paso, desplazamientos,
tamaños locales, número de componentes y bytes por real.
Le siguen las conservadas y primitivas interiores en orden
Fortran. El rango 0 publica `manifest` después de confirmar
tamaño y CRC-64 de todos los bloques.

Para reanudar, se pasa el mismo archivo de parámetros y el mismo
reparto a `grial_mpi` y se indica el directorio de la generación
mediante `GRIAL_RESTART_DIR`. Se puede cambiar `output_folder`.
El lector verifica el manifiesto, la configuración efectiva y
cada bloque, restaura los campos interiores, paso, tiempo y
`dt_cfl`. El manifiesto V2 conserva los ajustes y el estado de
la perturbación. Los checkpoints V1 se pueden abrir con
`perturbation = none`. Al comenzar la siguiente etapa se regeneran
los halos.

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `save_mpi_checkpoint` | Subrutina | Escribe y verifica los bloques por rango | [checkpoint_mpi.f90, L31](checkpoint_mpi.f90#L31) |
| `ensure_output_directory` | Subrutina | Crea la ruta para checkpoints o diagnósticos | [checkpoint_mpi.f90, L90](checkpoint_mpi.f90#L90) |
| `load_mpi_checkpoint` | Subrutina | Carga y valida los bloques del mismo reparto | [checkpoint_mpi.f90, L156](checkpoint_mpi.f90#L156) |
| `checkpoint_manifest` | Subrutina | Publica o valida el manifiesto de la generación | [checkpoint_mpi.f90, L211](checkpoint_mpi.f90#L211) |

## diagnostics_mpi — Modos, balances y evento del toro

`ppi_diagnostics = true` activa los balances y, cuando se resuelve el
azimut, los modos `m=1,2,3,4`. El rango 0 escribe
`ppi_modes.dat`, `global_diagnostics.dat` y `perturbation_events.dat`
en `output_folder/diagnostics_from_step_<paso>/`. Hay una muestra
inicial en arranque en frío, luego una por `diagnostic_stride` y
una al llegar a `final_time` si queda fuera de ese intervalo.
Al reanudar se crea otro directorio, con el mismo calendario de pasos
y sin repetir la muestra del checkpoint. Los archivos tienen las
mismas columnas que en el ejecutable sin MPI.

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `open_mpi_diagnostics` | Subrutina | Crea la salida del tramo en el rango 0 | [diagnostics_mpi.f90, L20](diagnostics_mpi.f90#L20) |
| `sample_mpi_diagnostics` | Subrutina | Reduce coeficientes, masas, extremos y conteos | [diagnostics_mpi.f90, L51](diagnostics_mpi.f90#L51) |
| `record_mpi_perturbation` | Subrutina | Registra el tiempo y los parámetros de inyección | [diagnostics_mpi.f90, L81](diagnostics_mpi.f90#L81) |
| `close_mpi_diagnostics` | Subrutina | Cierra las series del tramo | [diagnostics_mpi.f90, L93](diagnostics_mpi.f90#L93) |

## analysis/torus_initial_profiles — Programa auxiliar de perfiles del toro

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `torus_initial_profiles` | Programa | Rutinas internas del programa auxiliar | [analysis/torus_initial_profiles.f90, L2](analysis/torus_initial_profiles.f90#L2) |
| `real_argument` | Subrutina | Rutinas internas del programa auxiliar | [analysis/torus_initial_profiles.f90, L68](analysis/torus_initial_profiles.f90#L68) |
| `sample` | Subrutina | Rutinas internas del programa auxiliar | [analysis/torus_initial_profiles.f90, L77](analysis/torus_initial_profiles.f90#L77) |
