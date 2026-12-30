# Check the physical opening after the 1 ms command.
execute_process(
  COMMAND ${command}
  OUTPUT_VARIABLE
    output
    ECHO_OUTPUT_VARIABLE
    COMMAND_ERROR_IS_FATAL
    ANY)

string(
  REGEX MATCHALL
        "Opened [^\r\n]+"
        openings
        "${output}")
if(NOT
   openings
   MATCHES
   "^Opened Switch_fault_switch phase 1 at ([^ ]+) s$")
  message(FATAL_ERROR "Expected one phase A opening, got '${openings}'")
endif()
set(time "${CMAKE_MATCH_1}")
if(time LESS 0.001 OR time GREATER 0.009)
  message(FATAL_ERROR "Phase A opened outside the 1–9 ms window at ${time} s")
endif()
if(NOT
   output
   MATCHES
   "Pending openings 0[\r\n]"
   OR NOT
      output
      MATCHES
      "Reached 0[.]01 s")
  message(FATAL_ERROR "Expected completion at 10 ms with no pending openings")
endif()
