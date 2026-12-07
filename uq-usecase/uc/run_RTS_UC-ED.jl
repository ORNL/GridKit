using PowerSystems
using PowerSimulations
using HydroPowerSimulations
const PSI = PowerSimulations
const PSY = PowerSystems
using PowerGraphics
using PowerAnalytics
using Logging
using Printf
using Ipopt
using HiGHS
using Dates

# ── Parse CLI arguments ───────────────────────────────────────────────────────
sys_dir = "./serialized-inputs"
output_dir = "./results"

for i in 1:length(ARGS)
    if ARGS[i] == "--input-dir" && i < length(ARGS)
        sys_dir = ARGS[i+1]
    elseif ARGS[i] == "--output-dir" && i < length(ARGS)
        output_dir = ARGS[i+1]
    end
end

# Convert to absolute paths for consistent file resolution
sys_dir = abspath(sys_dir)
output_dir = abspath(output_dir)

@info "Using input systems from: $sys_dir"
@info "Using output directory: $output_dir"

# ── Solvers ───────────────────────────────────────────────────────────────────
solver_UC = optimizer_with_attributes(
    HiGHS.Optimizer,
    "mip_rel_gap" => 0.02,
    "log_to_console" => true,
    "output_flag" => true,
    "parallel" => "on",
    "random_seed" => 25,
)
solver_ED = optimizer_with_attributes(
    Ipopt.Optimizer,
    "print_level" => 3,
    "tol" => 1e-6,
    "acceptable_tol" => 1e-4,
)

t_script_start = time()

# ── Load systems from JSON ────────────────────────────────────────────────────
@info "Loading systems from JSON..."
t0 = time()

# PowerSystems.from_json() looks for HDF5 files relative to current directory
# Workaround: temporarily change to the system directory, load, then return
original_dir = pwd()
cd(sys_dir)
@info "  Loading Day-Ahead system from $(sys_dir)..."
sys_DA = PSY.from_json("sys_DA", PSY.System)

@info "  Loading Real-Time system from $(sys_dir)..."
sys_RT = PSY.from_json("sys_RT", PSY.System)
cd(original_dir)

t_load = time() - t0

# ── Templates ─────────────────────────────────────────────────────────────────
template_uc = template_unit_commitment(
    network = NetworkModel(DCPPowerModel; use_slacks = true);
    use_slacks = false,
)
set_device_model!(template_uc, ThermalStandard, ThermalStandardUnitCommitment)
set_device_model!(template_uc, HydroDispatch, HydroDispatchRunOfRiver)

template_ed = template_economic_dispatch(;
    network = NetworkModel(DCPPowerModel; use_slacks = true),
)

set_device_model!(template_ed, ThermalStandard, ThermalDispatchNoMin)
# Override default HVDCTwoTerminalDispatch (has binary direction var → Ipopt fails)
# with HVDCTwoTerminalLossless (no binaries) so ED stays LP-solvable with Ipopt.
# # old (0.30 / PSY4)
# set_device_model!(template_ed, TwoTerminalHVDCLine, HVDCTwoTerminalLossless)
# new (0.31+ / PSY5)
set_device_model!(template_ed, DeviceModel(TwoTerminalGenericHVDCLine, HVDCTwoTerminalLossless))


# ── Simulation ────────────────────────────────────────────────────────────────
models = SimulationModels(;
    decision_models = [
        DecisionModel(
            template_uc,
            sys_DA;
            optimizer = solver_UC,
            name = "UC",
            optimizer_solve_log_print = true,
        ),
        DecisionModel(template_ed, sys_RT; optimizer = solver_ED, name = "ED"),
    ],
)

feedforward = Dict(
    "ED" => [
        SemiContinuousFeedforward(;
            component_type = ThermalStandard,
            source = OnVariable,
            affected_values = [ActivePowerVariable],
        ),
    ],
)

DA_RT_sequence = SimulationSequence(;
    models = models,
    ini_cond_chronology = InterProblemChronology(),
    feedforwards = feedforward,
)

isdir(joinpath(output_dir, "RTS-store")) || mkpath(joinpath(output_dir, "RTS-store"))

sim = Simulation(;
    name = "rts-test",
    steps = 2,
    models = models,
    sequence = DA_RT_sequence,
    simulation_folder = joinpath(output_dir, "RTS-store"),
)

# ── Build & execute ───────────────────────────────────────────────────────────
@info "Building simulation..."
t0 = time()
build!(sim; console_level = Logging.Info, file_level = Logging.Debug)
t_build = time() - t0

@info "Executing simulation..."
t0 = time()
execute!(sim; enable_progress_bar = true)
t_execute = time() - t0

# Get results AFTER simulation completes
sim_results = SimulationResults(sim)
log_file = joinpath(dirname(sim_results.path), "simulation.log")

t_total = time() - t_script_start
@info "\n── Timing summary ───────────────────────────────────────────────────────────"
@info @sprintf("  Systems loaded : %6.1f s", t_load)
@info @sprintf("  Build          : %6.1f s", t_build)
@info @sprintf("  Execute        : %6.1f s", t_execute)
@info @sprintf("  Total          : %6.1f s  (%.1f min)", t_total, t_total / 60)

# Write execution details to log file
open(log_file, "w") do f
    println(f, "RTS UC-ED Simulation Log")
    println(f, "=" ^ 80)
    println(f, "Started: $(now())")
    println(f, "=" ^ 80)
    println(f, "")
    println(f, "Simulation results path: $(sim_results.path)")
    println(f, "Systems loaded: $(round(t_load, digits=1))s")
    println(f, "Build time: $(round(t_build, digits=1))s")
    println(f, "Execute time: $(round(t_execute, digits=1))s")
    println(f, "Total time: $(round(t_total, digits=1))s ($(round(t_total/60, digits=1)) min)")
    println(f, "Completed: $(now())")
    println(f, "Status: SUCCESS")
end


# ── Parse results & save fuel plots ──────────────────────────────────────────
# Suppress GR "cannot open display" warning on headless nodes
ENV["GKSwstype"] = "100"

function parse_results(sim)
    results    = SimulationResults(sim)
    uc_results = get_decision_problem_results(results, "UC")
    ed_results = get_decision_problem_results(results, "ED")

    store_dir    = results.path
    run_name     = basename(store_dir)
    plot_dir     = joinpath(dirname(dirname(store_dir)), "RTS-plots", run_name)
    mkpath(plot_dir)

    for (res, label) in [(uc_results, "UC"), (ed_results, "ED")]
        try
            plot_fuel(res; title = label, save = plot_dir, set_display = false)
        catch e
            @error "plot_fuel failed for $label" exception = (e, catch_backtrace())
        end
    end

    return uc_results, ed_results, run_name
end

uc_results, ed_results, run_name = parse_results(sim)

@info "Simulation results saved to: $(joinpath("RTS-store", run_name))"
@info "Plots saved to:           $(joinpath("RTS-plots", run_name))"

