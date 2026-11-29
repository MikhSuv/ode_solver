module adams
  use precision_mod

  implicit none
  private

  contains
    ! c(0:n-1) - коэффициенты полинома П_{m=lo, m /=j}^{lo+n-1} (z+m),
    ! c(k) стоит при z**k
    pure function poly_product(lo, n, j) result(c)
      integer, intent(in) :: lo, n, j
      real(dp) :: c(0, n-1)
      integer :: m, k, deg

      c = 0.0_dp
      c(0) = 1.0_dp
      deg = 0
      ! TODO: optimize loops
      do m = lo, lo + n - 1
        if (m == j) cycle
        do k = deg + 1, 1, -1
          c(k) = real(m, dp) * c(k) + c(k-1)
        end do
      end do
    end function poly_product

    pure function poly_integral(c) result(s)
      real(dp), intent(in) :: c(0:)
      real(dp) :: s
      integer :: k 

      s = 0.0_dp
      do k = 0, size(c) - 1
        s = s + c(k) / real(k + 1, dp)
      end do
    end function poly_integral

    pure function factorial(m) result(f)
      integer, intent(in) :: m
      real(dp) :: f
      integer :: i
      f = 1.0_dp
      do i = 2, m
        f = f * real(i, dp)
      end do
    end function factorial

    pure function adams_coeffs(lo, n) result(w)
      integer, intent(in) :: lo, n
      real(dp) :: w(lo:lo+n-1)
      integer :: j, k
      real(dp) :: sgn

      do j = lo, lo + n - 1
        k = j - lo
        sgn = merge(1.0_dp, -1.0_dp, mod(k,2 == 0))
        w(j) = sgn / (factorial(k) * factorial(n - 1 - k)) &
          * poly_integral(poly_product(lo, n, j))
      end do
    end function adams_coeffs

    pure function adams_explicit_coeffs(n) result(A)
      integer, intent(in) :: n 
      real(dp) :: A(0:n-1)

      A = adams_coeffs(0, n)
    end function adams_explicit_coeffs

    pure function adams_implicit_coeffs(n) result(B)
      integer, intent(in) :: n
      real(dp) :: B(-1, n-2)
      B = adams_coeffs(-1, n)
    end function adams_implicit_coeffs

end module adams
