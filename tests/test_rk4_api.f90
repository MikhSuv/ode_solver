! API and edge-case tests for solve_rk4.
program test_rk4_api
  use precision_mod, only: dp
  use rk4, only: solve_rk4
  use test_reference_problems, only: rhs_zero
  use test_support
  implicit none

  real(dp), parameter :: x0(3) = [1.0_dp, -2.0_dp, 3.0_dp]
  real(dp), allocatable :: x(:, :)
  integer :: i

  x = solve_rk4(rhs_zero, x0, 0.5_dp, 2.0_dp)
  call assert_equal_int(size(x, 1), 5, 'shape: n+1 rows for t_end/h = 4')
  call assert_equal_int(size(x, 2), 3, 'shape: component count')
  call assert_vector_close(x(1, :), x0, 1.0e-15_dp, 'initial condition preserved')
  do i = 1, size(x, 1)
    call assert_vector_close(x(i, :), x0, 1.0e-15_dp, &
      'zero RHS keeps the state constant')
  end do

  x = solve_rk4(rhs_zero, x0, 0.1_dp, 0.0_dp)
  call assert_equal_int(size(x, 1), 1, 't_end = 0: single row')
  call assert_vector_close(x(1, :), x0, 1.0e-15_dp, 't_end = 0: initial state')

  x = solve_rk4(rhs_zero, x0, 0.1_dp, 0.05_dp)
  call assert_equal_int(size(x, 1), 1, 't_end < h: single row')
  call assert_vector_close(x(1, :), x0, 1.0e-15_dp, 't_end < h: initial state')

  x = solve_rk4(rhs_zero, x0, 0.25_dp, 1.0_dp)
  call assert_equal_int(size(x, 1), 5, 'h = 0.25: n = 4')

  x = solve_rk4(rhs_zero, x0, 0.3_dp, 1.0_dp)
  call assert_equal_int(size(x, 1), 4, 'h = 0.3: n = 3 (floor)')

  deallocate(x)
  call finish()
end program test_rk4_api
