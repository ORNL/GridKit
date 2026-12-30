# Exercise the export format, including a one-phase tap on phase C.
string(RANDOM LENGTH 12 run)
set(dir "${CMAKE_CURRENT_BINARY_DIR}/texas-${run}")
file(MAKE_DIRECTORY "${dir}")
file(
  WRITE "${dir}/case.json"
  [=[
{"header":{},
"params":{"freq_base":60.0,"va_base":100000000.0},
"buses":[
{"class":"Bus","number":10000007,"params":{"N":1,"kv":0.208}},
{"class":"Bus","number":1,"params":{"N":3,"kv":12.47},"mon":["v"]}
],
"devices":[
{"class":"Transformer","id":"transformer_5","ports":{"bus1":1,"bus2":10000007},"phases":{"bus1":[3]},"params":{"N":1,"S":75000.0,"V1":7200.0,"V2":120.0,"f":60.0,"R":0.01,"X":0.08,"I0":0.005,"P0":150}},
{"class":"LoadRLC","id":"load_10000007","ports":{"bus":10000007},"params":{"N":1,"R":[100.0]}},
{"class":"Hygov","id":"hydro","ports":{"pmech":9},"params":{"Trate":100,"Rperm":0.05}},
{"class":"VoltageSource","id":"source","ports":{"bus":1},"params":{"N":3,"E":[0.0,0.0,0.0],"omega":376.99111843077515,"Y":{"D":[[1,0,0],[0,1,0],[0,0,1]]}}}
]}
]=])
file(
  WRITE "${dir}/state.json"
  [=[
{"frequency":60.0,
"buses":{
"1":{"v":[[0.0,0.0],[0.0,0.0],[0.0,0.0]]},
"10000007":{"v":[[0.0,0.0]]}
},
"devices":{
"hydro":{"omega":[1.0],"paux":[0.0],"pref":[0.025],"pmech":[0.5]},
"source":{"i":[[0.0,0.0],[0.0,0.0],[0.0,0.0]]},
"load_10000007":{"i":[[0.0,0.0]]},
"transformer_5":{"i12":[[0.0,0.0]]}
}}
]=])

execute_process(COMMAND "${program}" case.json state.json parts
                WORKING_DIRECTORY "${dir}" COMMAND_ERROR_IS_FATAL ANY)
execute_process(COMMAND "${program}" --verify parts/parts.json
                WORKING_DIRECTORY "${dir}" COMMAND_ERROR_IS_FATAL ANY)
file(READ "${dir}/parts/transmission.state.json" state)
string(
  JSON
  gate
  GET
  "${state}"
  devices
  hydro
  gate
  0)
if(NOT
   gate
   EQUAL
   0.5)
  message(FATAL_ERROR "Incorrect hydro governor gate")
endif()
file(READ "${dir}/parts/network1.case.json" model)
string(
  JSON
  phase
  GET
  "${model}"
  devices
  0
  ports
  bus1
  1)
if(NOT
   phase
   EQUAL
   3)
  message(FATAL_ERROR "Lost the primary phase")
endif()
string(
  JSON
  cores
  GET
  "${model}"
  devices
  0
  params
  num_cores)
string(
  JSON
  phases
  GET
  "${model}"
  buses
  0
  params
  num_phases)
if(NOT
   cores
   EQUAL
   1
   OR NOT
      phases
      EQUAL
      1)
  message(FATAL_ERROR "Incorrect transformer or phase count")
endif()
# Corrupt only the layout. The original model and state files remain valid.
function(reject_layout field value)
  file(READ "${dir}/parts/parts.json" plan)
  string(
    JSON
    bad
    SET
    "${plan}"
    partitions
    1
    "${field}"
    "${value}")
  file(WRITE "${dir}/parts/bad.json" "${bad}")
  execute_process(
    COMMAND "${program}" --verify parts/bad.json
    WORKING_DIRECTORY "${dir}"
    RESULT_VARIABLE result
    ERROR_VARIABLE reason)
  if(result EQUAL 0 OR NOT reason)
    message(FATAL_ERROR "Expected a diagnostic for invalid ${field}")
  endif()
endfunction()
reject_layout(rank 0)
reject_layout(rank 2)
reject_layout(interface_buses "[]")
reject_layout(interface_buses "[1,1]")
reject_layout(system_model_file [=["transmission.case.json"]=])
reject_layout(cost [=[{"fill":1,"bytes":1,"solve_seconds":1}]=])
# Sum independent blocks without binding a feeder to a rank.
function(check_plan expected)
  string(
    JSON
    actual
    GET
    "${plan}"
    partitions
    ${ARGN})
  if(NOT
     actual
     EQUAL
     expected)
    message(FATAL_ERROR "Expected ${expected} for ${ARGN}, got ${actual}")
  endif()
endfunction()
file(
  WRITE "${dir}/layout.json"
  [=[{"partitions":[{"system_model_file":"tx","rank":0},
                       {"system_model_file":"a"},
                       {"system_model_file":"b"}]}]=])
file(
  WRITE "${dir}/cost.json"
  "[{\"system_model_file\":\"${dir}/tx\",\"fill\":60,\"bytes\":600,\"solve_seconds\":0.6},
       {\"system_model_file\":\"${dir}/tx\",\"fill\":50,\"bytes\":500,\"solve_seconds\":0.5},
       {\"system_model_file\":\"${dir}/a\",\"fill\":80,\"bytes\":800,\"solve_seconds\":0.8},
       {\"system_model_file\":\"${dir}/b\",\"fill\":30,\"bytes\":300,\"solve_seconds\":0.3}]")
execute_process(
  COMMAND "${program}" --profile layout.json cost.json
  WORKING_DIRECTORY "${dir}"
  OUTPUT_VARIABLE plan COMMAND_ERROR_IS_FATAL ANY)
check_plan(
  110
  0
  cost
  fill)
check_plan(
  1100
  0
  cost
  bytes)
check_plan(0 0 rank)
check_plan(
  80
  1
  cost
  fill)
check_plan(
  30
  2
  cost
  fill)
string(
  JSON
  pin
  ERROR_VARIABLE
  reason
  GET
  "${plan}"
  partitions
  1
  rank)
if(NOT reason)
  message(FATAL_ERROR "A measured profile must remain rank independent")
endif()
file(WRITE "${dir}/empty.json" "[]")
execute_process(
  COMMAND "${program}" --profile layout.json empty.json
  WORKING_DIRECTORY "${dir}"
  RESULT_VARIABLE result
  ERROR_VARIABLE reason)
if(result EQUAL 0
   OR NOT
      reason
      MATCHES
      "Missing KLU costs")
  message(FATAL_ERROR "Expected a diagnostic for missing costs")
endif()

file(REMOVE_RECURSE "${dir}")
