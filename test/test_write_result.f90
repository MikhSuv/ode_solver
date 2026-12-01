! Tests for the result writer using synthetic data.
program test_write_result
  use precision_mod, only: dp
  use writeresult, only: write_result
  use test_support
  implicit none

  character(len=*), parameter :: filename = 'test_write_result.dat'

  real(dp), allocatable :: x(:, :)
  real(dp) :: t, first, second
  integer :: iunit, ios, line_count
  character(len=256) :: line

  allocate(x(0:2, 1:2))
  x(0, :) = [1.0_dp, 2.0_dp]
  x(1, :) = [3.0_dp, 4.0_dp]
  x(2, :) = [5.0_dp, 6.0_dp]

  call write_result(filename, x, 0.5_dp)

  open(newunit=iunit, file=filename, status='old', action='read', iostat=ios)
  call assert_equal_int(ios, 0, 'write_result: output file opens')
  if (ios /= 0) then
    call finish()
    error stop 'write_result: cannot open output file'
  end if

  line_count = 0
  do
    read(iunit, '(a)', iostat=ios) line
    if (ios /= 0) exit

    line_count = line_count + 1
    read(line, *, iostat=ios) t, first, second
    call assert_equal_int(ios, 0, 'write_result: line parses')
    if (ios /= 0) exit

    call assert_close(t, real(line_count - 1, dp) * 0.5_dp, 1.0e-15_dp, &
      'write_result: time value')
    call assert_close(first, x(line_count - 1, 1), 1.0e-15_dp, &
      'write_result: first component')
    call assert_close(second, x(line_count - 1, 2), 1.0e-15_dp, &
      'write_result: second component')
  end do

  close(iunit, status='delete')

  call assert_true(ios < 0, 'write_result: clean end of file')
  call assert_equal_int(line_count, 3, 'write_result: line count')

  deallocate(x)
  call finish()
end program test_write_result
