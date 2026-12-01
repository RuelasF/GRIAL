# ==========================================
# Makefile para GRIAL (General Relativistic Instability Accretion Laboratory)
# ==========================================

# Compilador y Banderas de optimización
FC = gfortran
ARCH_FLAGS ?= -march=native
FFLAGS = -O3 -fopenmp $(ARCH_FLAGS) -flto=auto -fno-math-errno -fno-trapping-math -ffree-line-length-none -cpp
#FFLAGS = -fopenmp -O0 -g -fbacktrace -Wall -Wextra -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow,underflow,denormal

# Nombre del ejecutable final
TARGET = grial
.DEFAULT_GOAL := all

.PHONY: all grhd2
all: $(TARGET) grhd2

# Compatibilidad con lanzadores anteriores; el ejecutable principal es grial.
grhd2: $(TARGET)
	ln -sfn $(TARGET) $@
TEST_HLLC_TARGET = tests/test_hllc_fluxes
TEST_GW_GEOMETRY_TARGET = tests/test_gw_geometry
TEST_GW_STRESS_TARGET = tests/test_gw_stress
TEST_PPI_GW_TARGET = tests/test_ppi_gw_diagnostics
TEST_FD_TARGET = tests/test_fd_initial
TEST_TORUS_PARAMETERS_TARGET = tests/test_torus_parameters
TEST_FM_TARGET = tests/test_fm_initial
TEST_POLAR_TARGET = tests/test_polar_boundaries
TEST_CFL_TARGET = tests/test_multidimensional_cfl
TEST_MINKOWSKI_SPHERICAL_TARGET = tests/test_minkowski_spherical
TEST_CASE_CORRECTIONS_TARGET = tests/test_case_corrections
TEST_CHECKPOINT_TARGET = tests/test_checkpoint_v5
TEST_OUTPUT_TARGET = tests/test_output_paths
TEST_ACC_RECON_TARGET = tests/test_accelerator_reconstruction
TEST_ACC_RHS_TARGET = tests/test_accelerator_rhs
TEST_NUMERICAL_TARGET = tests/test_numerical_diagnostics
TEST_SPATIAL_TARGET = tests/test_spatial_order
TEST_SENSOR_BOUNDARY_TARGET = tests/test_sensor_boundaries
TEST_SENSOR_SYMMETRY_TARGET = tests/test_sensor_symmetry
TEST_KHI_DIAGNOSTICS_TARGET = tests/test_khi_diagnostics
TEST_MICHEL_INITIAL_TARGET = tests/test_michel_initial
TEST_PRIMITIVE_RECOVERY_TARGET = tests/test_primitive_recovery
TEST_SRHD_CONSERVATION_TARGET = tests/test_srhd_conservation

.PHONY: server-broadwell openacc-p100 openacc-rtx4070 benchmark-jet-p100 test test-hllc test-gw test-gw-geometry test-gw-stress test-fd test-fm test-polar test-cfl test-minkowski-spherical test-cases test-checkpoint test-output test-acc-reconstruction test-acc-rhs clean

# Ejecutable transferible para Intel Xeon E5 v4 (Broadwell-EP).
server-broadwell:
	$(MAKE) clean
	$(MAKE) ARCH_FLAGS='-march=broadwell -mtune=broadwell' all

# NVIDIA Tesla P100 = Pascal, compute capability 6.0. No se usa -fast ni
# precisiones mixtas: todos los real*8 permanecen en IEEE FP64.
openacc-p100:
	$(MAKE) clean
	$(MAKE) FC=nvfortran FFLAGS='-O3 -acc=gpu -gpu=cc60,lineinfo -Minfo=accel -Mfree -Mextend -cpp -DUSE_OPENACC' all

# Compilación funcional para Zotz/RTX 4070 (Ada, CC 8.9). Conserva FP64;
# sirve para validar kernels, pero no representa el rendimiento FP64 de P100.
openacc-rtx4070:
	$(MAKE) clean
	$(MAKE) FC=nvfortran FFLAGS='-O3 -acc=gpu -gpu=cc89,lineinfo -Minfo=accel -Mfree -Mextend -cpp -DUSE_OPENACC' all

# Compila CPU y P100, ejecuta el mismo jet y compara tiempos y campos finales.
benchmark-jet-p100:
	bash benchmarks/jet/run_cpu_p100.sh

# Lista de archivos objeto en el orden estricto de dependencias
OBJS = variables.o \
       parameters.o \
       metrics.o \
       output.o \
       initialization.o \
       conditions.o \
       equations.o \
       fluxes.o \
       reconstruction.o \
       evolution.o \
       accelerator.o \
       grial.o

# Regla principal para construir el ejecutable
$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $(TARGET) $(OBJS)

test: test-hllc test-gw test-fd test-fm test-torus-parameters test-polar test-cfl test-minkowski-spherical test-cases test-checkpoint test-output test-acc-reconstruction test-acc-rhs test-numerical-diagnostics test-spatial-order test-sensor-boundaries test-sensor-symmetry test-khi-diagnostics test-michel-initial test-primitive-recovery test-srhd-conservation

.PHONY: test-srhd-conservation
test-srhd-conservation: variables.o parameters.o metrics.o conditions.o equations.o fluxes.o reconstruction.o evolution.o initialization.o tests/test_srhd_conservation.f90
	$(FC) $(FFLAGS) -o $(TEST_SRHD_CONSERVATION_TARGET) tests/test_srhd_conservation.f90 variables.o parameters.o metrics.o conditions.o equations.o fluxes.o reconstruction.o evolution.o initialization.o
	OMP_NUM_THREADS=1 ./$(TEST_SRHD_CONSERVATION_TARGET)

.PHONY: test-primitive-recovery
test-primitive-recovery: variables.o metrics.o equations.o tests/test_primitive_recovery.f90
	$(FC) $(FFLAGS) -o $(TEST_PRIMITIVE_RECOVERY_TARGET) tests/test_primitive_recovery.f90 variables.o metrics.o equations.o
	OMP_NUM_THREADS=1 ./$(TEST_PRIMITIVE_RECOVERY_TARGET)

.PHONY: test-sensor-symmetry
test-sensor-symmetry: variables.o reconstruction.o tests/test_sensor_symmetry.f90
	$(FC) $(FFLAGS) -o $(TEST_SENSOR_SYMMETRY_TARGET) tests/test_sensor_symmetry.f90 variables.o reconstruction.o
	OMP_NUM_THREADS=4 ./$(TEST_SENSOR_SYMMETRY_TARGET)

.PHONY: test-michel-initial
test-michel-initial: variables.o metrics.o conditions.o tests/test_michel_initial.f90
	$(FC) $(FFLAGS) -o $(TEST_MICHEL_INITIAL_TARGET) tests/test_michel_initial.f90 variables.o metrics.o conditions.o
	OMP_NUM_THREADS=1 ./$(TEST_MICHEL_INITIAL_TARGET)

.PHONY: test-khi-diagnostics
test-khi-diagnostics: variables.o metrics.o conditions.o output.o tests/test_khi_diagnostics.f90
	$(FC) $(FFLAGS) -o $(TEST_KHI_DIAGNOSTICS_TARGET) tests/test_khi_diagnostics.f90 variables.o metrics.o conditions.o output.o
	OMP_NUM_THREADS=1 ./$(TEST_KHI_DIAGNOSTICS_TARGET)

.PHONY: test-sensor-boundaries
test-sensor-boundaries: variables.o parameters.o metrics.o conditions.o equations.o fluxes.o reconstruction.o initialization.o tests/test_sensor_boundaries.f90
	$(FC) $(FFLAGS) -o $(TEST_SENSOR_BOUNDARY_TARGET) tests/test_sensor_boundaries.f90 variables.o parameters.o metrics.o conditions.o equations.o fluxes.o reconstruction.o initialization.o
	OMP_NUM_THREADS=1 ./$(TEST_SENSOR_BOUNDARY_TARGET)

.PHONY: test-spatial-order
test-spatial-order: variables.o metrics.o equations.o fluxes.o reconstruction.o tests/test_spatial_order.f90
	$(FC) $(FFLAGS) -o $(TEST_SPATIAL_TARGET) tests/test_spatial_order.f90 variables.o metrics.o equations.o fluxes.o reconstruction.o
	OMP_NUM_THREADS=1 ./$(TEST_SPATIAL_TARGET)

.PHONY: test-numerical-diagnostics
test-numerical-diagnostics: variables.o metrics.o equations.o fluxes.o reconstruction.o tests/test_numerical_diagnostics.f90
	$(FC) $(FFLAGS) -o $(TEST_NUMERICAL_TARGET) tests/test_numerical_diagnostics.f90 variables.o metrics.o equations.o fluxes.o reconstruction.o
	OMP_NUM_THREADS=4 ./$(TEST_NUMERICAL_TARGET)

test-hllc: variables.o metrics.o equations.o fluxes.o tests/test_hllc_fluxes.f90
	$(FC) $(FFLAGS) -o $(TEST_HLLC_TARGET) tests/test_hllc_fluxes.f90 variables.o metrics.o equations.o fluxes.o
	./$(TEST_HLLC_TARGET)

test-gw-geometry: variables.o metrics.o conditions.o output.o tests/test_gw_geometry.f90
	$(FC) $(FFLAGS) -o $(TEST_GW_GEOMETRY_TARGET) tests/test_gw_geometry.f90 variables.o metrics.o conditions.o output.o
	./$(TEST_GW_GEOMETRY_TARGET)

test-gw-stress: variables.o metrics.o conditions.o output.o tests/test_gw_stress.f90
	$(FC) $(FFLAGS) -o $(TEST_GW_STRESS_TARGET) tests/test_gw_stress.f90 variables.o metrics.o conditions.o output.o
	./$(TEST_GW_STRESS_TARGET)

test-gw: test-gw-geometry test-gw-stress test-ppi-gw

.PHONY: test-ppi-gw
test-ppi-gw: variables.o metrics.o conditions.o equations.o output.o tests/test_ppi_gw_diagnostics.f90
	$(FC) $(FFLAGS) -o $(TEST_PPI_GW_TARGET) tests/test_ppi_gw_diagnostics.f90 variables.o metrics.o conditions.o equations.o output.o
	@fixture_dir=$$(mktemp -d /tmp/grial_ppi_gw_XXXXXX); OMP_NUM_THREADS=1 ./$(TEST_PPI_GW_TARGET) "$$fixture_dir"

test-fd: variables.o metrics.o conditions.o tests/test_fd_initial.f90
	$(FC) $(FFLAGS) -o $(TEST_FD_TARGET) tests/test_fd_initial.f90 variables.o metrics.o conditions.o
	./$(TEST_FD_TARGET)

.PHONY: torus-profiles
torus-profiles: variables.o metrics.o conditions.o analysis/torus_initial_profiles.f90
	$(FC) $(FFLAGS) -o analysis/torus_initial_profiles analysis/torus_initial_profiles.f90 variables.o metrics.o conditions.o

.PHONY: test-torus-parameters
test-torus-parameters: variables.o parameters.o tests/test_torus_parameters.f90
	$(FC) $(FFLAGS) -o $(TEST_TORUS_PARAMETERS_TARGET) tests/test_torus_parameters.f90 variables.o parameters.o
	./$(TEST_TORUS_PARAMETERS_TARGET)

test-fm: variables.o metrics.o conditions.o tests/test_fm_initial.f90
	$(FC) $(FFLAGS) -o $(TEST_FM_TARGET) tests/test_fm_initial.f90 variables.o metrics.o conditions.o
	./$(TEST_FM_TARGET)

test-polar: variables.o metrics.o conditions.o tests/test_polar_boundaries.f90
	$(FC) $(FFLAGS) -o $(TEST_POLAR_TARGET) tests/test_polar_boundaries.f90 variables.o metrics.o conditions.o
	./$(TEST_POLAR_TARGET)

test-cfl: variables.o metrics.o equations.o fluxes.o reconstruction.o evolution.o tests/test_multidimensional_cfl.f90
	$(FC) $(FFLAGS) -o $(TEST_CFL_TARGET) tests/test_multidimensional_cfl.f90 variables.o metrics.o equations.o fluxes.o reconstruction.o evolution.o
	./$(TEST_CFL_TARGET)

test-minkowski-spherical: variables.o metrics.o tests/test_minkowski_spherical.f90
	$(FC) $(FFLAGS) -o $(TEST_MINKOWSKI_SPHERICAL_TARGET) tests/test_minkowski_spherical.f90 variables.o metrics.o
	./$(TEST_MINKOWSKI_SPHERICAL_TARGET)

test-cases: variables.o parameters.o metrics.o conditions.o equations.o fluxes.o initialization.o tests/test_case_corrections.f90
	$(FC) $(FFLAGS) -o $(TEST_CASE_CORRECTIONS_TARGET) tests/test_case_corrections.f90 variables.o parameters.o metrics.o conditions.o equations.o fluxes.o initialization.o
	./$(TEST_CASE_CORRECTIONS_TARGET)

test-checkpoint: variables.o metrics.o conditions.o output.o tests/test_checkpoint_v5.f90
	$(FC) $(FFLAGS) -o $(TEST_CHECKPOINT_TARGET) tests/test_checkpoint_v5.f90 variables.o metrics.o conditions.o output.o
	./$(TEST_CHECKPOINT_TARGET)

test-output: variables.o metrics.o conditions.o output.o tests/test_output_paths.f90
	$(FC) $(FFLAGS) -o $(TEST_OUTPUT_TARGET) tests/test_output_paths.f90 variables.o metrics.o conditions.o output.o
	./$(TEST_OUTPUT_TARGET)

test-acc-reconstruction: variables.o reconstruction.o tests/test_accelerator_reconstruction.f90
	$(FC) $(FFLAGS) -o $(TEST_ACC_RECON_TARGET) tests/test_accelerator_reconstruction.f90 variables.o reconstruction.o
	./$(TEST_ACC_RECON_TARGET)

test-acc-rhs: variables.o metrics.o equations.o fluxes.o reconstruction.o evolution.o tests/test_accelerator_rhs.f90
	$(FC) $(FFLAGS) -o $(TEST_ACC_RHS_TARGET) tests/test_accelerator_rhs.f90 variables.o metrics.o equations.o fluxes.o reconstruction.o evolution.o
	./$(TEST_ACC_RHS_TARGET)

# Regla genérica para compilar archivos .f90 a objetos .o
%.o: %.f90
	$(FC) $(FFLAGS) -c $<

# --- DEPENDENCIAS DE LOS MÓDULOS ---
# Esto le dice a Make qué debe compilarse antes que otra cosa
metrics.o: variables.o
parameters.o: variables.o
output.o: variables.o metrics.o conditions.o
initialization.o: variables.o parameters.o metrics.o conditions.o fluxes.o
conditions.o: variables.o metrics.o
equations.o: variables.o metrics.o
fluxes.o: variables.o equations.o metrics.o
reconstruction.o: variables.o
evolution.o: variables.o reconstruction.o fluxes.o equations.o
accelerator.o: variables.o
grial.o: variables.o parameters.o metrics.o initialization.o conditions.o equations.o fluxes.o reconstruction.o evolution.o accelerator.o output.o

# Limpiar archivos compilados (comando: make clean)
clean:
	rm -f $(TEST_PPI_GW_TARGET)
	rm -f analysis/torus_initial_profiles
	rm -f *.o *.mod $(TARGET) grhd2 $(TEST_HLLC_TARGET) $(TEST_GW_GEOMETRY_TARGET) $(TEST_GW_STRESS_TARGET) $(TEST_FD_TARGET) $(TEST_FM_TARGET) $(TEST_TORUS_PARAMETERS_TARGET) $(TEST_POLAR_TARGET) $(TEST_CFL_TARGET) $(TEST_MINKOWSKI_SPHERICAL_TARGET) $(TEST_CASE_CORRECTIONS_TARGET) $(TEST_CHECKPOINT_TARGET) $(TEST_OUTPUT_TARGET) $(TEST_ACC_RECON_TARGET) $(TEST_ACC_RHS_TARGET) $(TEST_NUMERICAL_TARGET) $(TEST_SPATIAL_TARGET) $(TEST_SENSOR_BOUNDARY_TARGET) $(TEST_SENSOR_SYMMETRY_TARGET) $(TEST_KHI_DIAGNOSTICS_TARGET) $(TEST_MICHEL_INITIAL_TARGET) $(TEST_PRIMITIVE_RECOVERY_TARGET) $(TEST_SRHD_CONSERVATION_TARGET)
