# Simulate a GasTranSim case folder with the ideal gas law and write output.json.
#
#     julia simulate.jl OnePipeFast <output folder>
#
# The references use GasTranSim commit 4a21da8.

using GasTranSim

case = joinpath(abspath(ARGS[1]), "")
output = joinpath(abspath(ARGS[2]), "")
mkpath(output)

ts = initialize_simulator(case; eos = :ideal)
run_simulator!(ts; showprogress = false, turnoffprogressbar = true)
write_output(ts; output_path = output, output_file = "output.json", final_state_file = "final_state.json")
