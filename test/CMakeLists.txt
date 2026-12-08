add_library(ode_test_support STATIC
  test_support.f90
  test_reference_problems.f90
)

setup_library(ode_test_support)
configure_ode_target(ode_test_support)
target_link_libraries(ode_test_support PUBLIC ode_solver)

function(add_ode_test name)
  add_executable(${name} ${name}.f90)
  target_link_libraries(${name} PRIVATE ode_test_support)
  configure_ode_executable(${name})

  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    LABELS "unit"
  )
endfunction()

add_ode_test(test_rk4_reference)
add_ode_test(test_rk4_api)
add_ode_test(test_write_result)
add_ode_test(test_step_count)
add_ode_test(test_adams_coeffs)
add_ode_test(test_adams_explicit)
add_ode_test(test_adams_implicit)
