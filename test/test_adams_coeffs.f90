! Tests for the Adams-Bashforth (explicit) and Adams-Moulton (implicit)
! coefficient generators.
program test_adams_coeffs
  use precision_mod, only: dp
  use adams, only: adams_explicit_coeffs, adams_implicit_coeffs
  use test_support
  implicit none

  real(dp), parameter :: tol = 1.0e-13_dp

  call test_known_explicit()
  call test_known_implicit()
  call test_moment_conditions()
  call finish()

contains
  ! Reference Adams-Bashforth weights for n = 1..6.
  subroutine test_known_explicit()
    call assert_vector_close(adams_explicit_coeffs(1), &
      [1.0_dp], tol, 'A(n=1)')
    call assert_vector_close(adams_explicit_coeffs(2), &
      [3.0_dp / 2.0_dp, -1.0_dp / 2.0_dp], tol, 'A(n=2)')
    call assert_vector_close(adams_explicit_coeffs(3), &
      [23.0_dp / 12.0_dp, -16.0_dp / 12.0_dp, 5.0_dp / 12.0_dp], &
      tol, 'A(n=3)')
    call assert_vector_close(adams_explicit_coeffs(4), &
      [55.0_dp / 24.0_dp, -59.0_dp / 24.0_dp, 37.0_dp / 24.0_dp, &
      -9.0_dp / 24.0_dp], tol, 'A(n=4)')
    call assert_vector_close(adams_explicit_coeffs(5), &
      [1901.0_dp / 720.0_dp, -2774.0_dp / 720.0_dp, &
      2616.0_dp / 720.0_dp, -1274.0_dp / 720.0_dp, &
      251.0_dp / 720.0_dp], tol, 'A(n=5)')
    call assert_vector_close(adams_explicit_coeffs(6), &
      [4277.0_dp / 1440.0_dp, -2641.0_dp / 480.0_dp, &
      4991.0_dp / 720.0_dp, -3649.0_dp / 720.0_dp, &
      959.0_dp / 480.0_dp, -95.0_dp / 288.0_dp], tol, 'A(n=6)')
  end subroutine test_known_explicit

  ! Reference Adams-Moulton weights for n = 1..6.
  subroutine test_known_implicit()
    call assert_vector_close(adams_implicit_coeffs(1), &
      [1.0_dp], tol, 'B(n=1)')
    call assert_vector_close(adams_implicit_coeffs(2), &
      [1.0_dp / 2.0_dp, 1.0_dp / 2.0_dp], tol, 'B(n=2)')
    call assert_vector_close(adams_implicit_coeffs(3), &
      [5.0_dp / 12.0_dp, 8.0_dp / 12.0_dp, -1.0_dp / 12.0_dp], &
      tol, 'B(n=3)')
    call assert_vector_close(adams_implicit_coeffs(4), &
      [9.0_dp / 24.0_dp, 19.0_dp / 24.0_dp, -5.0_dp / 24.0_dp, &
      1.0_dp / 24.0_dp], tol, 'B(n=4)')
    call assert_vector_close(adams_implicit_coeffs(5), &
      [251.0_dp / 720.0_dp, 646.0_dp / 720.0_dp, &
      -264.0_dp / 720.0_dp, 106.0_dp / 720.0_dp, &
      -19.0_dp / 720.0_dp], tol, 'B(n=5)')
    call assert_vector_close(adams_implicit_coeffs(6), &
      [95.0_dp / 288.0_dp, 1427.0_dp / 1440.0_dp, &
      -133.0_dp / 240.0_dp, 241.0_dp / 720.0_dp, &
      -173.0_dp / 1440.0_dp, 3.0_dp / 160.0_dp], tol, 'B(n=6)')
  end subroutine test_known_implicit

  ! An n-node Adams rule integrates polynomials of degree up to n-1 exactly:
  !   sum_j w_j * (-j)^p = integral_0^1 s^p ds = 1/(p+1),  p = 0..n-1.
  subroutine test_moment_conditions()
    integer, parameter :: nmax = 6
    integer :: n, p

    do n = 1, nmax
      do p = 0, n - 1
        call check_moment(adams_explicit_coeffs(n), 0, n, p, 'A')
        call check_moment(adams_implicit_coeffs(n), -1, n, p, 'B')
      end do
    end do
  end subroutine test_moment_conditions

  ! coeffs(i) corresponds to node index j = lo + i - 1.
  subroutine check_moment(coeffs, lo, n, p, name)
    real(dp), intent(in) :: coeffs(:)
    integer, intent(in) :: lo, n, p
    character(len=*), intent(in) :: name

    real(dp) :: lhs, expected, term, magnitude
    integer :: i, j
    character(len=80) :: label

    lhs = 0.0_dp
    magnitude = 0.0_dp
    do i = 1, n
      j = lo + i - 1
      term = coeffs(i) * (-real(j, dp))**p
      lhs = lhs + term
      magnitude = magnitude + abs(term)
    end do

    expected = 1.0_dp / real(p + 1, dp)
    write(label, '(a,a,i0,a,i0)') name, ' moment condition n=', n, ' p=', p
    call assert_true(abs(lhs - expected) <= tol * max(1.0_dp, magnitude), &
      trim(label))
  end subroutine check_moment
end program test_adams_coeffs
