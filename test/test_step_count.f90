! Tests for number_of_steps.
program test_step_count
  use precision_mod, only: dp
  use step_count, only: number_of_steps
  use test_support
  implicit none

  call assert_equal_int(number_of_steps(100.0_dp, 1.0e-4_dp), 1000000, &
    't_end = 100, h = 1e-4')
  call assert_equal_int(number_of_steps(1.0_dp, 0.1_dp), 10, 't_end = 1, h = 0.1')
  call assert_equal_int(number_of_steps(2.0_dp, 0.5_dp), 4, 't_end = 2, h = 0.5')

  ! In double precision 0.7/0.1 = 6.999999999999999 and
  ! 0.3/0.1 = 2.9999999999999996; the last step must not be lost.
  call assert_equal_int(number_of_steps(0.7_dp, 0.1_dp), 7, 't_end = 0.7, h = 0.1')
  call assert_equal_int(number_of_steps(0.3_dp, 0.1_dp), 3, 't_end = 0.3, h = 0.1')
  call assert_equal_int(number_of_steps(3.0_dp * 0.3_dp, 0.3_dp), 3, &
    't_end = 3*h, h = 0.3')

  ! t_end is not a multiple of h: the last step is dropped.
  call assert_equal_int(number_of_steps(1.0_dp, 0.3_dp), 3, 't_end = 1, h = 0.3')
  call assert_equal_int(number_of_steps(0.25_dp, 0.1_dp), 2, 't_end = 0.25, h = 0.1')
  call assert_equal_int(number_of_steps(0.699999_dp, 0.1_dp), 6, &
    't_end = 0.699999, h = 0.1')

  call assert_equal_int(number_of_steps(0.05_dp, 0.1_dp), 0, 't_end < h: no steps')
  call assert_equal_int(number_of_steps(0.0_dp, 0.1_dp), 0, 't_end = 0: no steps')

  call finish()
end program
