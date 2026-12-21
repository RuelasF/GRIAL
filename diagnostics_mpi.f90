module diagnostics_mpi
  use iso_fortran_env, only: error_unit, int64
  use mpi_f08, only: MPI_Reduce, MPI_Abort, MPI_COMM_WORLD, MPI_DOUBLE_PRECISION, &
                     MPI_INTEGER8, MPI_SUM, MPI_MIN, MPI_MAX
  use variables, only: PPI_MAX_MODE, n_steps, integration_time, output_folder, &
                       perturbation_type, perturbation_seed, perturbation_amplitude, perturbation_mode
  use output, only: accumulate_ppi_modes, ppi_mode_values, accumulate_global_diagnostics, &
                    ppi_modes_header, global_diagnostics_header, perturbation_events_header, &
                    ppi_modes_format, global_diagnostics_format, perturbation_event_format
  use checkpoint_mpi, only: ensure_output_directory
  implicit none
  private
  public :: open_mpi_diagnostics, sample_mpi_diagnostics, record_mpi_perturbation, close_mpi_diagnostics

  integer :: modes_unit, balances_unit, events_unit
  logical :: azimuthal_modes

contains

  subroutine open_mpi_diagnostics(rank, has_azimuth)
    integer, intent(in) :: rank
    logical, intent(in) :: has_azimuth
    integer :: status
    character(len=40) :: segment
    character(len=:), allocatable :: directory

    azimuthal_modes = has_azimuth
    if (rank /= 0) return
    write(segment, '("diagnostics_from_step_",I0.9)') n_steps
    directory = trim(output_folder)//'/'//trim(segment)
    call ensure_output_directory(directory, status)
    call check_diagnostic_io(status, directory)
    if (azimuthal_modes) call open_diagnostic_file(modes_unit, directory//'/ppi_modes.dat', ppi_modes_header)
    call open_diagnostic_file(balances_unit, directory//'/global_diagnostics.dat', global_diagnostics_header)
    call open_diagnostic_file(events_unit, directory//'/perturbation_events.dat', perturbation_events_header)
  end subroutine open_mpi_diagnostics

  subroutine open_diagnostic_file(unit_file, path, header)
    integer, intent(out) :: unit_file
    character(len=*), intent(in) :: path, header
    integer :: status

    open(newunit=unit_file, file=path, status='new', action='write', iostat=status)
    call check_diagnostic_io(status, path)
    write(unit_file,'(A)',iostat=status) header
    call check_diagnostic_io(status, path)
    flush(unit_file, iostat=status)
    call check_diagnostic_io(status, path)
  end subroutine open_diagnostic_file

  subroutine sample_mpi_diagnostics(rank)
    integer, intent(in) :: rank
    integer, parameter :: imag_start = 2+PPI_MAX_MODE, totals_start = 2+2*PPI_MAX_MODE
    real*8 :: local(totals_start+2), sums(totals_start+2), mode_values(2+4*PPI_MAX_MODE)
    real*8 :: local_minima(2), local_maxima(3), minima(2), maxima(3)
    integer(int64) :: local_counts(2), counts(2)
    integer :: status

    local = 0.0d0
    if (azimuthal_modes) call accumulate_ppi_modes(local(1), local(2:imag_start-1), local(imag_start:totals_start-1))
    call accumulate_global_diagnostics(local(totals_start:), local_minima, local_maxima, local_counts)
    call MPI_Reduce(local, sums, size(local), MPI_DOUBLE_PRECISION, MPI_SUM, 0, MPI_COMM_WORLD)
    call MPI_Reduce(local_minima, minima, size(minima), MPI_DOUBLE_PRECISION, MPI_MIN, 0, MPI_COMM_WORLD)
    call MPI_Reduce(local_maxima, maxima, size(maxima), MPI_DOUBLE_PRECISION, MPI_MAX, 0, MPI_COMM_WORLD)
    call MPI_Reduce(local_counts, counts, size(counts), MPI_INTEGER8, MPI_SUM, 0, MPI_COMM_WORLD)
    if (rank /= 0) return

    if (azimuthal_modes) then
      call ppi_mode_values(integration_time, sums(1), sums(2:imag_start-1), sums(imag_start:totals_start-1), mode_values)
      write(modes_unit,ppi_modes_format,iostat=status) mode_values
      call check_diagnostic_io(status, 'ppi_modes.dat')
      flush(modes_unit, iostat=status)
      call check_diagnostic_io(status, 'ppi_modes.dat')
    end if
    write(balances_unit,global_diagnostics_format,iostat=status) integration_time, sums(totals_start:), minima, maxima, counts
    call check_diagnostic_io(status, 'global_diagnostics.dat')
    flush(balances_unit, iostat=status)
    call check_diagnostic_io(status, 'global_diagnostics.dat')
  end subroutine sample_mpi_diagnostics

  subroutine record_mpi_perturbation(rank)
    integer, intent(in) :: rank
    integer :: status

    if (rank /= 0) return
    write(events_unit,perturbation_event_format,iostat=status) integration_time, &
      perturbation_type, perturbation_seed, perturbation_amplitude, perturbation_mode
    call check_diagnostic_io(status, 'perturbation_events.dat')
    flush(events_unit, iostat=status)
    call check_diagnostic_io(status, 'perturbation_events.dat')
  end subroutine record_mpi_perturbation

  subroutine close_mpi_diagnostics(rank)
    integer, intent(in) :: rank
    integer :: status

    if (rank /= 0) return
    if (azimuthal_modes) then
      close(modes_unit, iostat=status)
      call check_diagnostic_io(status, 'ppi_modes.dat')
    end if
    close(balances_unit, iostat=status)
    call check_diagnostic_io(status, 'global_diagnostics.dat')
    close(events_unit, iostat=status)
    call check_diagnostic_io(status, 'perturbation_events.dat')
  end subroutine close_mpi_diagnostics

  subroutine check_diagnostic_io(status, path)
    integer, intent(in) :: status
    character(len=*), intent(in) :: path

    if (status == 0) return
    write(error_unit,'(A,A,1X,I0)') 'MPI diagnostics: error de E/S en ', path, status
    call MPI_Abort(MPI_COMM_WORLD, 1)
  end subroutine check_diagnostic_io
end module diagnostics_mpi
