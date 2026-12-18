program test_shifted_radial_metric
  use variables, only: use_log_r, r_shift, radius_from_x, radius_to_x, radial_jacobian_at, &
                       ny, bh_mass, a_spin, geom_type, metric_type
  use metrics, only: set_metric_type, calculate_metric, calculate_christoffel_symbols, calculate_metric_derivatives
  implicit none

  integer :: model, ir, i, j, k
  real*8, parameter :: tolerance = 5.0d-13, theta = 0.91d0
  real*8 :: r, x_log, jac, scale(0:3), alpha, beta(3), gamma(3,3), inv(0:3,0:3), det, dlna(0:3)
  real*8 :: alpha_r, beta_r(3), gamma_r(3,3), inv_r(0:3,0:3), det_r, dlna_r(0:3)
  real*8 :: chris(0:3,0:3,0:3), chris_r(0:3,0:3,0:3), expected_chris(0:3,0:3,0:3)
  real*8 :: dg(0:3,0:3,1:3), dg_r(0:3,0:3,1:3), g_r(0:3,0:3), expected

  ny = 8
  bh_mass = 1.0d0
  r_shift = 5.0d0
  do model = 1, 3
    geom_type = 'Spherical'
    a_spin = 0.0d0
    select case (model)
    case (1)
      metric_type = 'Minkowski'
    case (2)
      metric_type = 'Eddington-Finkelstein'
    case (3)
      metric_type = 'Kerr-Schild'
      geom_type = 'Spheroidal'
      a_spin = 0.9d0
    end select
    do ir = 1, 3
      r = 1.2d0 * 5.0d0**(ir-1)
      use_log_r = .false.
      call set_metric_type()
      call calculate_metric(r, theta, alpha_r, beta_r, gamma_r, inv_r, det_r, dlna_r)
      call calculate_christoffel_symbols(r, theta, chris_r)
      call calculate_metric_derivatives(r, theta, dg_r)
      g_r(1:3,1:3) = gamma_r
      g_r(1:3,0) = matmul(gamma_r,beta_r)
      g_r(0,1:3) = g_r(1:3,0)
      g_r(0,0) = dot_product(beta_r,g_r(1:3,0)) - alpha_r**2

      use_log_r = .true.
      call set_metric_type()
      x_log = radius_to_x(r)
      jac = r + r_shift
      scale = [1.0d0, jac, 1.0d0, 1.0d0]
      call check('inverse map', radius_from_x(x_log), r)
      call check('radial Jacobian', radial_jacobian_at(x_log), jac)
      call calculate_metric(x_log, theta, alpha, beta, gamma, inv, det, dlna)
      call calculate_christoffel_symbols(x_log, theta, chris)
      call calculate_metric_derivatives(x_log, theta, dg)
      call check('lapse', alpha, alpha_r)
      call check('determinant', det, det_r*jac**2)
      do i = 0, 3
        call check('d ln(lapse)', dlna(i), dlna_r(i)*scale(i))
        if (i > 0) call check('shift', beta(i), beta_r(i)/scale(i))
        do j = 0, 3
          if (i > 0 .and. j > 0) call check('spatial metric', gamma(i,j), gamma_r(i,j)*scale(i)*scale(j))
          call check('inverse metric', inv(i,j), inv_r(i,j)/(scale(i)*scale(j)))
          do k = 1, 3
            expected = dg_r(i,j,k)*scale(i)*scale(j)*scale(k)
            if (k == 1 .and. i == 1) expected = expected + g_r(i,j)*scale(i)*scale(j)
            if (k == 1 .and. j == 1) expected = expected + g_r(i,j)*scale(i)*scale(j)
            call check('metric derivative', dg(i,j,k), expected)
          end do
          do k = 0, 3
            expected_chris(i,j,k) = chris_r(i,j,k)*scale(j)*scale(k)/scale(i)
          end do
        end do
      end do
      expected_chris(1,1,1) = expected_chris(1,1,1) + 1.0d0
      if (maxval(abs(chris - expected_chris)/max(1.0d0,abs(expected_chris))) > tolerance) then
        error stop 'shifted radial Christoffel transformation'
      end if
    end do
  end do
  write(*,'(A)') 'SHIFTED RADIAL METRIC TESTS PASSED'

contains

  subroutine check(label, actual, reference)
    character(len=*), intent(in) :: label
    real*8, intent(in) :: actual, reference
    if (abs(actual - reference) <= tolerance*max(1.0d0,abs(reference))) return
    print *, trim(metric_type), r, label, actual, reference
    error stop 'shifted radial metric transformation'
  end subroutine check
end program test_shifted_radial_metric
