program main
  use precision_mod
  use problem_conditions
  use rk4
  use adams
  use writeresult
  implicit none

  real(dp), allocatable :: x(:, :), x_rk(:, :)

  ! x(i, :) = X(t_i), t_i = i*h, for i = 0..n.
  x_rk = solve_rk4(f, x_0, h, t_end)
  call write_result("rk.dat", x_rk, h)

  x = solve_adams_explicit(f, x_0, h, t_end, adams_order)
  call write_result("ae.dat", x, h)
  ! print '(a, es10.3)', 'max |ae - rk| = ', maxval(abs(x - x_rk))

  x = solve_adams_implicit(f, x_0, h, t_end, adams_order)
  call write_result("ai.dat", x, h)
  ! print '(a, es10.3)', 'max |ai - rk| = ', maxval(abs(x - x_rk))

  deallocate(x, x_rk)
end program
