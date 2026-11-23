! Accuracy and convergence-order tests for RK4 on reference problems.
program test_rk4_reference
  use precision_mod, only: dp
  use rk4, only: solve_rk4
  use test_reference_problems
  use test_support
  implicit none

  real(dp), parameter :: t_end = 1.0_dp
  real(dp), parameter :: h_coarse = 0.1_dp
  real(dp), parameter :: h_fine = 0.05_dp

  real(dp), allocatable :: x(:, :)
  real(dp) :: error_coarse, error_fine, ratio

  call check_sin()
  call check_cos()
  call check_harmonic()
  call check_exp()
  call check_polynomial()

  if (allocated(x)) deallocate(x)
  call finish()

contains
  subroutine check_sin()
    x = solve_rk4(rhs_sin, [0.0_dp], h_coarse, t_end)
    error_coarse = max_error_1d(x, h_coarse, exact_sin)

    x = solve_rk4(rhs_sin, [0.0_dp], h_fine, t_end)
    error_fine = max_error_1d(x, h_fine, exact_sin)

    call assert_true(error_coarse < 1.0e-5_dp, 'sin: coarse error < 1e-5')
    call assert_true(error_fine < 1.0e-6_dp, 'sin: fine error < 1e-6')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, &
      'sin: fourth-order convergence')
  end subroutine check_sin

  subroutine check_cos()
    x = solve_rk4(rhs_cos, [1.0_dp], h_coarse, t_end)
    error_coarse = max_error_1d(x, h_coarse, exact_cos)

    x = solve_rk4(rhs_cos, [1.0_dp], h_fine, t_end)
    error_fine = max_error_1d(x, h_fine, exact_cos)

    call assert_true(error_coarse < 1.0e-5_dp, 'cos: coarse error < 1e-5')
    call assert_true(error_fine < 1.0e-6_dp, 'cos: fine error < 1e-6')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, &
      'cos: fourth-order convergence')
  end subroutine check_cos

  subroutine check_harmonic()
    x = solve_rk4(rhs_harmonic, [0.0_dp, 1.0_dp], h_coarse, t_end)
    error_coarse = max(max_error_component(x, h_coarse, 1, exact_sin), &
      max_error_component(x, h_coarse, 2, exact_cos))

    x = solve_rk4(rhs_harmonic, [0.0_dp, 1.0_dp], h_fine, t_end)
    error_fine = max(max_error_component(x, h_fine, 1, exact_sin), &
      max_error_component(x, h_fine, 2, exact_cos))

    call assert_true(error_coarse < 1.0e-5_dp, 'harmonic: coarse error < 1e-5')
    call assert_true(error_fine < 1.0e-6_dp, 'harmonic: fine error < 1e-6')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, &
      'harmonic: fourth-order convergence')
  end subroutine check_harmonic

  subroutine check_exp()
    x = solve_rk4(rhs_exp, [1.0_dp], h_coarse, t_end)
    error_coarse = max_error_1d(x, h_coarse, exact_exp)

    x = solve_rk4(rhs_exp, [1.0_dp], h_fine, t_end)
    error_fine = max_error_1d(x, h_fine, exact_exp)

    call assert_true(error_coarse < 1.0e-5_dp, 'exp: coarse error < 1e-5')
    call assert_true(error_fine < 1.0e-6_dp, 'exp: fine error < 1e-6')
    ratio = error_coarse / error_fine
    call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, &
      'exp: fourth-order convergence')
  end subroutine check_exp

  subroutine check_polynomial()
    x = solve_rk4(rhs_poly, [0.0_dp], h_coarse, t_end)
    error_coarse = max_error_1d(x, h_coarse, exact_poly)

    call assert_true(error_coarse < 1.0e-13_dp, &
      'poly: RK4 integrates t^3 exactly')
  end subroutine check_polynomial
end program test_rk4_reference
