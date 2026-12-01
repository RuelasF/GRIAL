# Rutinas de GRIAL hidrodinámico

Las tablas enlazan los procedimientos de cada módulo y programa con su archivo fuente. El número indica la línea de declaración en esta versión.

## variables — Estado compartido, índices y contadores

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `count_numerical_event` | Subrutina | Contadores y reconocimiento de la geometría | [variables.f90, L309](variables.f90#L309) |
| `record_numerical_change` | Subrutina | Contadores y reconocimiento de la geometría | [variables.f90, L320](variables.f90#L320) |
| `is_polar_geometry` | Función | Contadores y reconocimiento de la geometría | [variables.f90, L331](variables.f90#L331) |

## parameters — Lectura y validación del archivo de parámetros

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `read_parameter_header` | Subrutina | Lectura, validación y resumen | [parameters.f90, L27](parameters.f90#L27) |
| `read_parameter_file` | Subrutina | Lectura, validación y resumen | [parameters.f90, L95](parameters.f90#L95) |
| `validate_parameters` | Subrutina | Lectura, validación y resumen | [parameters.f90, L385](parameters.f90#L385) |
| `validate_initial_parameters` | Subrutina | Lectura, validación y resumen | [parameters.f90, L521](parameters.f90#L521) |
| `initial_parameters_are_finite` | Función | Lectura, validación y resumen | [parameters.f90, L636](parameters.f90#L636) |
| `print_parameter_summary` | Subrutina | Lectura, validación y resumen | [parameters.f90, L671](parameters.f90#L671) |
| `print_initial_parameter_summary` | Subrutina | Lectura, validación y resumen | [parameters.f90, L698](parameters.f90#L698) |
| `register_key` | Subrutina | Claves y aplicabilidad | [parameters.f90, L743](parameters.f90#L743) |
| `is_restart_control` | Función | Claves y aplicabilidad | [parameters.f90, L766](parameters.f90#L766) |
| `is_initial_condition_key` | Función | Claves y aplicabilidad | [parameters.f90, L787](parameters.f90#L787) |
| `initial_parameter_applies` | Función | Claves y aplicabilidad | [parameters.f90, L806](parameters.f90#L806) |
| `parse_integer_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L839](parameters.f90#L839) |
| `parse_real_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L851](parameters.f90#L851) |
| `parse_pi_coefficient` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L863](parameters.f90#L863) |
| `parse_logical_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L893](parameters.f90#L893) |
| `parse_string_value` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L912](parameters.f90#L912) |
| `parse_problem` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L941](parameters.f90#L941) |
| `parse_metric` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L994](parameters.f90#L994) |
| `parse_geometry` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1014](parameters.f90#L1014) |
| `parse_vtk_mapping` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1036](parameters.f90#L1036) |
| `parse_reconstruction` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1053](parameters.f90#L1053) |
| `parse_riemann_solver` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1071](parameters.f90#L1071) |
| `parse_tvd_limiter` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1085](parameters.f90#L1085) |
| `parse_perturbation` | Subrutina | Interpretación de valores y opciones | [parameters.f90, L1101](parameters.f90#L1101) |
| `problem_label` | Función | Etiquetas y errores | [parameters.f90, L1118](parameters.f90#L1118) |
| `lowercase` | Función | Etiquetas y errores | [parameters.f90, L1143](parameters.f90#L1143) |
| `parameter_error` | Subrutina | Etiquetas y errores | [parameters.f90, L1158](parameters.f90#L1158) |

## initialization — Configuración de cada problema y construcción de la malla

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `choose_numerical_architecture` | Subrutina | Esquema y malla | [initialization.f90, L23](initialization.f90#L23) |
| `allocate_and_grid` | Subrutina | Esquema y malla | [initialization.f90, L89](initialization.f90#L89) |
| `precalculate_metric_cache` | Subrutina | Geometría precalculada | [initialization.f90, L268](initialization.f90#L268) |
| `initialize_problem` | Subrutina | Selección e inicialización | [initialization.f90, L397](initialization.f90#L397) |
| `setup_sod` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L505](initialization.f90#L505) |
| `setup_strong_shock` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L532](initialization.f90#L532) |
| `setup_shu_osher` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L559](initialization.f90#L559) |
| `setup_kelvin_helmholtz` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L588](initialization.f90#L588) |
| `setup_axisymmetric_jet` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L619](initialization.f90#L619) |
| `setup_convergence_test` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L651](initialization.f90#L651) |
| `setup_michel_accretion` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L678](initialization.f90#L678) |
| `setup_dust_accretion` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L706](initialization.f90#L706) |
| `setup_offaxis_blast` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L730](initialization.f90#L730) |
| `setup_font_daigne_equatorial` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L760](initialization.f90#L760) |
| `setup_font_daigne_sagital` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L790](initialization.f90#L790) |
| `setup_font_daigne` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L817](initialization.f90#L817) |
| `setup_fishbone_moncrief_equatorial` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L845](initialization.f90#L845) |
| `setup_fishbone_moncrief_sagittal` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L852](initialization.f90#L852) |
| `setup_fishbone_moncrief` | Subrutina | Parámetros predeterminados de cada caso | [initialization.f90, L859](initialization.f90#L859) |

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
| `metric_derivs_minkowski_spherical_log` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L371](metrics.f90#L371) |
| `christoffel_minkowski_spherical_log` | Subrutina | Minkowski cartesiana y esférica | [metrics.f90, L389](metrics.f90#L389) |
| `metric_cylindrical` | Subrutina | Geometría cilíndrica | [metrics.f90, L419](metrics.f90#L419) |
| `christoffel_cylindrical` | Subrutina | Geometría cilíndrica | [metrics.f90, L452](metrics.f90#L452) |
| `metric_derivs_cylindrical` | Subrutina | Geometría cilíndrica | [metrics.f90, L469](metrics.f90#L469) |
| `metric_ef_phys` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L492](metrics.f90#L492) |
| `christoffel_ef_phys` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L553](metrics.f90#L553) |
| `metric_derivs_ef_phys` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L590](metrics.f90#L590) |
| `metric_ef_log` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L612](metrics.f90#L612) |
| `christoffel_ef_log` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L672](metrics.f90#L672) |
| `metric_derivs_ef_log` | Subrutina | Eddington–Finkelstein con radio físico o logarítmico | [metrics.f90, L714](metrics.f90#L714) |
| `metric_ks_phys` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L753](metrics.f90#L753) |
| `metric_derivs_ks_phys` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L844](metrics.f90#L844) |
| `christoffel_ks_phys` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L926](metrics.f90#L926) |
| `metric_ks_log` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L998](metrics.f90#L998) |
| `metric_derivs_ks_log` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L1091](metrics.f90#L1091) |
| `christoffel_ks_log` | Subrutina | Kerr–Schild con radio físico o logarítmico | [metrics.f90, L1186](metrics.f90#L1186) |
| `calculate_stress_energy_tensor` | Subrutina | Tensor de energía-momento del fluido | [metrics.f90, L1251](metrics.f90#L1251) |

## conditions — Datos iniciales, perturbaciones y fronteras

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `set_initial_conditions` | Subrutina | Llenado de los campos iniciales | [conditions.f90, L27](conditions.f90#L27) |
| `prepare_case_boundary_data` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L224](conditions.f90#L224) |
| `cache_michel_injector` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L236](conditions.f90#L236) |
| `evaluate_dust_accretion_state` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L256](conditions.f90#L256) |
| `setup_michel_accretion_initial` | Subrutina | Fronteras de acreción y solución de Michel | [conditions.f90, L291](conditions.f90#L291) |
| `michel_inflow_speed` | Función | Fronteras de acreción y solución de Michel | [conditions.f90, L352](conditions.f90#L352) |
| `michel_bernoulli_residual` | Función | Fronteras de acreción y solución de Michel | [conditions.f90, L423](conditions.f90#L423) |
| `setup_font_daigne_initial` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L434](conditions.f90#L434) |
| `setup_stationary_torus_initial` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L441](conditions.f90#L441) |
| `prepare_font_daigne` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L510](conditions.f90#L510) |
| `evaluate_font_daigne_state` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L585](conditions.f90#L585) |
| `prepare_fishbone_moncrief` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L645](conditions.f90#L645) |
| `fishbone_moncrief_orbit` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L679](conditions.f90#L679) |
| `evaluate_fishbone_moncrief_state` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L700](conditions.f90#L700) |
| `torus_metric_components` | Subrutina | Equilibrios Font–Daigne y Fishbone–Moncrief | [conditions.f90, L727](conditions.f90#L727) |
| `set_reproducible_random_seed` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L737](conditions.f90#L737) |
| `inject_pressure_noise` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L755](conditions.f90#L755) |
| `inject_density_mode` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L839](conditions.f90#L839) |
| `inject_density_noise` | Subrutina | Semilla e inyección de perturbaciones | [conditions.f90, L882](conditions.f90#L882) |
| `set_boundary_conditions` | Subrutina | Fronteras físicas | [conditions.f90, L925](conditions.f90#L925) |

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
| `update_adaptive_dt` | Subrutina | Condición CFL | [evolution.f90, L217](evolution.f90#L217) |

## output — Archivos, reinicio y observables

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `initialize_radial_mass_output` | Subrutina | Balance radial y contadores numéricos | [output.f90, L37](output.f90#L37) |
| `accumulate_radial_mass_budget` | Subrutina | Balance radial y contadores numéricos | [output.f90, L54](output.f90#L54) |
| `write_radial_mass_budget` | Subrutina | Balance radial y contadores numéricos | [output.f90, L60](output.f90#L60) |
| `initialize_numerical_output` | Subrutina | Balance radial y contadores numéricos | [output.f90, L73](output.f90#L73) |
| `write_numerical_diagnostics` | Subrutina | Balance radial y contadores numéricos | [output.f90, L90](output.f90#L90) |
| `initialize_text_file` | Subrutina | Archivos de texto y manifiesto | [output.f90, L102](output.f90#L102) |
| `write_run_manifest` | Subrutina | Archivos de texto y manifiesto | [output.f90, L117](output.f90#L117) |
| `initialize_auxiliary_output` | Subrutina | Archivos de texto y manifiesto | [output.f90, L182](output.f90#L182) |
| `save_vtk_data` | Subrutina | Escritura VTK | [output.f90, L232](output.f90#L232) |
| `save_vtk_polar_unstructured` | Subrutina | Escritura VTK | [output.f90, L351](output.f90#L351) |
| `write_vtk_cell_data` | Subrutina | Escritura VTK | [output.f90, L478](output.f90#L478) |
| `save_vtk_at_time` | Subrutina | Escritura VTK | [output.f90, L536](output.f90#L536) |
| `save_checkpoint` | Subrutina | Checkpoint y reinicio | [output.f90, L555](output.f90#L555) |
| `read_checkpoint_metadata` | Subrutina | Checkpoint y reinicio | [output.f90, L615](output.f90#L615) |
| `read_checkpoint_state` | Subrutina | Checkpoint y reinicio | [output.f90, L695](output.f90#L695) |
| `write_checkpoint_initial_parameters` | Subrutina | Checkpoint y reinicio | [output.f90, L725](output.f90#L725) |
| `read_checkpoint_initial_parameters` | Subrutina | Checkpoint y reinicio | [output.f90, L759](output.f90#L759) |
| `write_initial_parameters_manifest` | Subrutina | Manifiesto de condiciones iniciales | [output.f90, L794](output.f90#L794) |
| `manifest_real` | Subrutina | Manifiesto de condiciones iniciales | [output.f90, L872](output.f90#L872) |
| `kerr_schild_spheroidal_position` | Subrutina | Coordenadas para visualización y extracción | [output.f90, L884](output.f90#L884) |
| `vtk_polar_position` | Subrutina | Coordenadas para visualización y extracción | [output.f90, L912](output.f90#L912) |
| `gw_cartesian_kinematics` | Subrutina | Diagnóstico cuadrupolar de la materia | [output.f90, L938](output.f90#L938) |
| `finn_evans_cell_stress` | Subrutina | Diagnóstico cuadrupolar de la materia | [output.f90, L978](output.f90#L978) |
| `calc_gw_strain` | Subrutina | Diagnóstico cuadrupolar de la materia | [output.f90, L993](output.f90#L993) |
| `calc_m_dot` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1092](output.f90#L1092) |
| `calc_ppi_modes` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1136](output.f90#L1136) |
| `calc_global_diagnostics` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1193](output.f90#L1193) |
| `calc_khi_diagnostics` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1272](output.f90#L1272) |
| `write_perturbation_event` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1311](output.f90#L1311) |
| `calc_convergence_norms` | Subrutina | Acreción, modos, diagnósticos globales y normas | [output.f90, L1327](output.f90#L1327) |

## grial — Programa principal e integración SSP-RK3

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `grial` | Programa | Control de la simulación | [grial.f90, L9](grial.f90#L9) |
| `wall_time_seconds` | Función | Tiempo de reloj | [grial.f90, L421](grial.f90#L421) |

## analysis/torus_initial_profiles — Programa auxiliar de perfiles del toro

| Procedimiento | Tipo | Responsabilidad | Fuente |
|---|---|---|---|
| `torus_initial_profiles` | Programa | Rutinas internas del programa auxiliar | [analysis/torus_initial_profiles.f90, L2](analysis/torus_initial_profiles.f90#L2) |
| `real_argument` | Subrutina | Rutinas internas del programa auxiliar | [analysis/torus_initial_profiles.f90, L68](analysis/torus_initial_profiles.f90#L68) |
| `sample` | Subrutina | Rutinas internas del programa auxiliar | [analysis/torus_initial_profiles.f90, L77](analysis/torus_initial_profiles.f90#L77) |
