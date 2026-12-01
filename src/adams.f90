module adams
  use precision_mod, only: dp

  implicit none
  private

  public :: adams_explicit_coeffs, adams_implicit_coeffs

contains
  ! Coefficients p(0:n) of the polynomial
  !   P(z) = product_{m=lo}^{lo+n-1} (z + m),
  ! where p(k) multiplies z**k.
  pure function polynomial_product(lo, n) result(p)
    integer, intent(in) :: lo, n
    real(dp) :: p(0:n)
    integer :: m, k, deg

    p = 0.0_dp
    p(0) = 1.0_dp
    deg = 0

    do m = lo, lo + n - 1
      ! Multiply the current polynomial by (z + m).  The loop runs downwards
      ! so that p(k-1) still holds the value from the previous degree; the
      ! constant term is updated separately.
      do k = deg + 1, 1, -1
        p(k) = p(k - 1) + real(m, dp) * p(k)
      end do
      p(0) = real(m, dp) * p(0)
      deg = deg + 1
    end do
  end function polynomial_product

  ! Table of factorials: f(k) = k! for k = 0..n-1.
  pure function factorial_table(n) result(f)
    integer, intent(in) :: n
    real(dp) :: f(0:n-1)
    integer :: k

    f(0) = 1.0_dp
    do k = 1, n - 1
      f(k) = f(k - 1) * real(k, dp)
    end do
  end function factorial_table

  ! Generic Adams weights for nodes z = -j, j = lo..lo+n-1.
  ! The result is indexed by j and has the same bounds as the node range.
  pure function adams_coeffs(lo, n) result(w)
    integer, intent(in) :: lo, n
    real(dp) :: w(lo:lo+n-1)
    real(dp) :: p(0:n), q(0:n-1), fact(0:n-1)
    real(dp) :: sgn, integral
    integer :: j, k, i

    if (n < 1) error stop 'adams_coeffs: n must be positive'

    ! With a single node the interpolating polynomial is constant.
    if (n == 1) then
      w(lo) = 1.0_dp
      return
    end if

    p = polynomial_product(lo, n)
    fact = factorial_table(n)

    do j = lo, lo + n - 1
      k = j - lo

      ! Synthetic division of P(z) by (z + j): P = (z + j) * q.
      ! The recurrence q(i-1) = p(i) - j*q(i) follows from
      ! p(i) = q(i-1) + j*q(i).
      q(n - 1) = p(n)
      do i = n - 1, 1, -1
        q(i - 1) = p(i) - real(j, dp) * q(i)
      end do

      ! Integral of q over [0, 1].
      integral = 0.0_dp
      do i = 0, n - 1
        integral = integral + q(i) / real(i + 1, dp)
      end do

      ! (-1)^k, where k = j - lo.
      sgn = merge(1.0_dp, -1.0_dp, mod(k, 2) == 0)
      w(j) = sgn * integral / (fact(k) * fact(n - 1 - k))
    end do
  end function adams_coeffs

  ! Adams-Bashforth weights A(0:n-1); A(j) multiplies f(t_i - j*h).
  pure function adams_explicit_coeffs(n) result(A)
    integer, intent(in) :: n
    real(dp) :: A(0:n-1)

    A = adams_coeffs(0, n)
  end function adams_explicit_coeffs

  ! Adams-Moulton weights B(-1:n-2); B(j) multiplies f(t_i - j*h).
  pure function adams_implicit_coeffs(n) result(B)
    integer, intent(in) :: n
    real(dp) :: B(-1:n-2)

    B = adams_coeffs(-1, n)
  end function adams_implicit_coeffs
end module adams
