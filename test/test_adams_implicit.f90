! Accuracy and API tests for the interpolation Adams method.
program test_adams_implicit
  use precision_mod, only: dp
  use rk4, only: solve_rk4
  use adams, only: solve_adams_explicit, solve_adams_implicit
  use test_reference_problems
  use test_support
  implicit none

  real(dp), parameter :: t_end = 1.0_dp
  real(dp), parameter :: h_coarse = 0.1_dp
  real(dp), parameter :: h_fine = 0.05_dp
  integer, parameter :: n = 4

  real(dp), allocatable :: x(:, :), x_ref(:, :)
  real(dp) :: error_coarse, error_fine, ratio
  integer :: i

  call check_sin()
  call check_exp()
  call check_harmonic()
  call check_polynomial()
  call check_start_with_rk4()
  call check_agrees_with_rk4()
  call check_first_order()
  call check_second_order()
  call check_short_interval()
  call check_zero_rhs()
  call check_stiff_decay()

  if (allocated(x)) deallocate(x)
  if (allocated(x_ref)) deallocate(x_ref)
  call finish()

contains
  subroutine check_sin()
    x = solve_adams_implicit(rhs_sin, [0.0_dp], h_coarse, t_end, n)
    error_coarse = max_error_1d(x, h_coarse, exact_sin)

    x = solve_adams_implicit(rhs_sin, [0.0_dp], h_fine, t_end, n)
    error_fine = max_error_1d(x, h_fine, exact_sin)

    call assert_true(error_coarse < 1.0e-4_dp, 'sin: coarse error < 1e-4')
    call assert_true(error_fine < 1.0e-5_dp, 'sin: fine error < 1e-5')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, &
      'sin: fourth-order convergence')
  end subroutine check_sin

  subroutine check_exp()
    x = solve_adams_implicit(rhs_exp, [1.0_dp], h_coarse, t_end, n)
    error_coarse = max_error_1d(x, h_coarse, exact_exp)

    x = solve_adams_implicit(rhs_exp, [1.0_dp], h_fine, t_end, n)
    error_fine = max_error_1d(x, h_fine, exact_exp)

    call assert_true(error_coarse < 1.0e-4_dp, 'exp: coarse error < 1e-4')
    call assert_true(error_fine < 1.0e-5_dp, 'exp: fine error < 1e-5')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, &
      'exp: fourth-order convergence')
  end subroutine check_exp

  subroutine check_harmonic()
    x = solve_adams_implicit(rhs_harmonic, [0.0_dp, 1.0_dp], h_coarse, t_end, n)
    error_coarse = max(max_error_component(x, h_coarse, 1, exact_sin), &
      max_error_component(x, h_coarse, 2, exact_cos))

    x = solve_adams_implicit(rhs_harmonic, [0.0_dp, 1.0_dp], h_fine, t_end, n)
    error_fine = max(max_error_component(x, h_fine, 1, exact_sin), &
      max_error_component(x, h_fine, 2, exact_cos))

    call assert_true(error_coarse < 1.0e-4_dp, 'harmonic: coarse error < 1e-4')
    call assert_true(error_fine < 1.0e-5_dp, 'harmonic: fine error < 1e-5')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, &
      'harmonic: fourth-order convergence')
  end subroutine check_harmonic

  subroutine check_polynomial()
    ! The method of order 4 integrates x' = t^3 exactly.
    x = solve_adams_implicit(rhs_poly, [0.0_dp], h_coarse, t_end, n)
    error_coarse = max_error_1d(x, h_coarse, exact_poly)

    call assert_true(error_coarse < 1.0e-13_dp, &
      'poly: the method integrates t^3 exactly')
  end subroutine check_polynomial

  subroutine check_start_with_rk4()
    ! The first n-1 steps are made by RK4, so they coincide with the RK4 steps.
    x = solve_adams_implicit(rhs_exp, [1.0_dp], h_coarse, t_end, n)
    x_ref = solve_rk4(rhs_exp, [1.0_dp], h_coarse, t_end)

    call assert_equal_int(size(x, 1), size(x_ref, 1), 'shape: as many rows as RK4')
    call assert_equal_int(size(x, 2), 1, 'shape: component count')
    call assert_vector_close(x(1, :), [1.0_dp], 1.0e-15_dp, &
      'initial condition preserved')
    call assert_true(maxval(abs(x(1:n, :) - x_ref(1:n, :))) <= 1.0e-15_dp, &
      'the first n-1 steps are exactly the RK4 steps')
  end subroutine check_start_with_rk4

  subroutine check_agrees_with_rk4()
    ! On a fine grid the solution is close to the RK4 solution: the difference
    ! is of the order of the error of the methods, h**4.
    x = solve_adams_implicit(rhs_harmonic, [0.0_dp, 1.0_dp], 0.01_dp, t_end, n)
    x_ref = solve_rk4(rhs_harmonic, [0.0_dp, 1.0_dp], 0.01_dp, t_end)

    call assert_true(maxval(abs(x - x_ref)) < 1.0e-8_dp, &
      'fine grid: close to the RK4 solution')
  end subroutine check_agrees_with_rk4

  subroutine check_first_order()
    ! The method of order 1 is the implicit Euler method,
    ! X_{i+1} = X_i + h*f_{i+1}, so for f(t, x) = x every step divides x
    ! by 1 - h.
    x = solve_adams_implicit(rhs_exp, [1.0_dp], 0.1_dp, 0.3_dp, 1)

    call assert_equal_int(size(x, 1), 4, 'n = 1: shape')
    call assert_close(x(2, 1), 1.0_dp / 0.9_dp, 1.0e-13_dp, &
      'n = 1: first implicit Euler step')
    call assert_close(x(3, 1), 1.0_dp / 0.9_dp**2, 1.0e-13_dp, &
      'n = 1: second implicit Euler step')
    call assert_close(x(4, 1), 1.0_dp / 0.9_dp**3, 1.0e-13_dp, &
      'n = 1: third implicit Euler step')
  end subroutine check_first_order

  subroutine check_second_order()
    ! The method of order 2 is the trapezoidal rule,
    ! X_{i+1} = X_i + h*(f_{i+1} + f_i)/2, so for f(t, x) = x every step
    ! multiplies x by (1 + h/2)/(1 - h/2); X_1 is the RK4 step.
    x = solve_adams_implicit(rhs_exp, [1.0_dp], 0.1_dp, 0.3_dp, 2)

    call assert_equal_int(size(x, 1), 4, 'n = 2: shape')
    call assert_close(x(3, 1), x(2, 1) * 1.05_dp / 0.95_dp, 1.0e-13_dp, &
      'n = 2: second step is the trapezoidal rule')
    call assert_close(x(4, 1), x(3, 1) * 1.05_dp / 0.95_dp, 1.0e-13_dp, &
      'n = 2: third step is the trapezoidal rule')
  end subroutine check_second_order

  subroutine check_short_interval()
    ! Fewer than n-1 steps fit into the interval: the result is the RK4 one.
    x = solve_adams_implicit(rhs_exp, [1.0_dp], 0.1_dp, 0.25_dp, n)
    x_ref = solve_rk4(rhs_exp, [1.0_dp], 0.1_dp, 0.25_dp)

    call assert_equal_int(size(x, 1), 3, 'short interval: n+1 rows for t_end/h = 2')
    call assert_true(maxval(abs(x - x_ref)) <= 1.0e-15_dp, 'short interval: pure RK4')

    ! Exactly n-1 steps: the RK4 start covers the whole interval.
    x = solve_adams_implicit(rhs_exp, [1.0_dp], 0.1_dp, 0.3_dp, n)
    x_ref = solve_rk4(rhs_exp, [1.0_dp], 0.1_dp, 0.3_dp)

    call assert_equal_int(size(x, 1), 4, 'n-1 steps: n rows')
    call assert_true(maxval(abs(x - x_ref)) <= 1.0e-15_dp, 'n-1 steps: pure RK4')
  end subroutine check_short_interval

  subroutine check_zero_rhs()
    x = solve_adams_implicit(rhs_zero, [1.0_dp, -2.0_dp], 0.5_dp, 2.0_dp, n)

    call assert_equal_int(size(x, 1), 5, 'zero RHS: n+1 rows for t_end/h = 4')
    do i = 1, 5
      call assert_vector_close(x(i, :), [1.0_dp, -2.0_dp], 1.0e-15_dp, &
        'zero RHS keeps the state constant')
    end do
  end subroutine check_zero_rhs

  subroutine check_stiff_decay()
    ! For x' = -decay_rate*x with decay_rate*h = 2 the extrapolation method of
    ! order 4 is unstable, while the interpolation one is stable.
    x_ref = solve_adams_explicit(rhs_decay, [1.0_dp], 0.1_dp, 3.0_dp, n)
    call assert_true(abs(x_ref(31, 1)) > 1.0e3_dp, &
      'decay: extrapolation method grows')

    x = solve_adams_implicit(rhs_decay, [1.0_dp], 0.1_dp, 3.0_dp, n)
    call assert_true(maxval(abs(x)) <= 1.0_dp, &
      'decay: interpolation method is bounded')
    call assert_true(abs(x(31, 1)) < 1.0e-2_dp, &
      'decay: interpolation method decays')
  end subroutine check_stiff_decay
end program
