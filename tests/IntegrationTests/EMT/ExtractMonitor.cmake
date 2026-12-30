foreach(rank RANGE 0 1)
  execute_process(COMMAND "${program}" reflection.rank${rank}.bin
                  OUTPUT_VARIABLE extracted COMMAND_ERROR_IS_FATAL ANY)
  file(READ "reflection.rank${rank}.csv" expected)
  if(NOT
     extracted
     STREQUAL
     expected)
    message(FATAL_ERROR "Binary monitor on rank ${rank} changed the samples")
  endif()
endforeach()
