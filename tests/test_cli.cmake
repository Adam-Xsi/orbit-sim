# CLI argument validation checks. Run with:
#   cmake -DCLI=<path to orbit_sim_cli> -P tests/test_cli.cmake
if(NOT CLI)
  message(FATAL_ERROR "CLI must be set")
endif()

function(expect_failure label)
  execute_process(COMMAND ${CLI} --scenario leo ${ARGN}
                  RESULT_VARIABLE rc ERROR_VARIABLE err OUTPUT_VARIABLE out)
  if(NOT rc STREQUAL "2")
    message(FATAL_ERROR "${label}: expected exit code 2, got '${rc}'\n${err}")
  endif()
  if(NOT err MATCHES "^Error: ")
    message(FATAL_ERROR "${label}: expected an 'Error:' message, got:\n${err}")
  endif()
  if(out MATCHES "terminate|Scenario:")
    message(FATAL_ERROR "${label}: unexpected output:\n${out}")
  endif()
  message(STATUS "${label}: exit ${rc}, ${err}")
endfunction()

expect_failure("--dt abc" --dt abc)
expect_failure("--dt 0" --dt 0)
expect_failure("--dt -1" --dt -1)
expect_failure("--dt nan" --dt nan)
expect_failure("--dt 5x" --dt 5x)
expect_failure("--duration 0" --duration 0)
expect_failure("--duration -3" --duration -3)
expect_failure("--duration abc" --duration abc)
expect_failure("--stride 0" --stride 0)
expect_failure("--stride -1" --stride -1)
expect_failure("--stride abc" --stride abc)

execute_process(COMMAND ${CLI} --scenario leo --dt 5 --duration 100 --stride 2
                RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT rc STREQUAL "0" OR NOT out MATCHES "dt=5 s")
  message(FATAL_ERROR "valid arguments: expected exit code 0 and dt=5 s, got '${rc}'\n${out}${err}")
endif()
message(STATUS "valid arguments: exit 0")
