"""
build_and_serialize.jl

Build RTS-GMLC systems and serialize to JSON + HDF5 files.
This separates data from the binary compilation step.

Usage:
    julia --project=. build_and_serialize.jl [--output-dir ./serialized-inputs]

Output:
    Creates sys_DA.json, sys_DA_time_series_storage.h5, sys_DA_metadata.json
    and sys_RT.json, sys_RT_time_series_storage.h5, sys_RT_metadata.json
    in ./serialized-inputs/ (or specified directory)
"""

using PowerSystems
using PowerSystemCaseBuilder
using Logging
const PSY = PowerSystems

# Parse CLI arguments
output_dir = "./serialized-inputs"
for i in 1:length(ARGS)
    if ARGS[i] == "--output-dir" && i < length(ARGS)
        output_dir = ARGS[i+1]
    end
end

# Convert to absolute path to ensure from_json() can find HDF5 files from any working directory
output_dir = abspath(output_dir)

# Create output directory if it doesn't exist
mkpath(output_dir)

@info "Building systems and serializing to $output_dir"

# Build Day-Ahead System
@info "Building Day-Ahead system..."
t0 = time()
sys_DA = build_system(PSISystems, "modified_RTS_GMLC_DA_sys"; skip_serialization = true)

# Remove SynchronousCondenser (PSCB 2.2.1 compatibility bug)
for d in collect(PSY.get_components(PSY.SynchronousCondenser, sys_DA))
    PSY.remove_component!(sys_DA, d)
end
t_build_da = time() - t0

# Serialize Day-Ahead System
@info "Serializing Day-Ahead system..."
t0 = time()
sys_DA_path = joinpath(output_dir, "sys_DA")
to_json(sys_DA, sys_DA_path; force=true)
t_serial_da = time() - t0

# Build Real-Time System
@info "Building Real-Time system..."
t0 = time()
sys_RT = build_system(PSISystems, "modified_RTS_GMLC_RT_sys"; skip_serialization = true)

# Remove SynchronousCondenser
for d in collect(PSY.get_components(PSY.SynchronousCondenser, sys_RT))
    PSY.remove_component!(sys_RT, d)
end
t_build_rt = time() - t0

# Serialize Real-Time System
@info "Serializing Real-Time system..."
t0 = time()
sys_RT_path = joinpath(output_dir, "sys_RT")
to_json(sys_RT, sys_RT_path; force=true)
t_serial_rt = time() - t0

# Report file sizes
println("\n" * "="^70)
println("SERIALIZATION COMPLETE")
println("="^70)
for sys_name in ["sys_DA", "sys_RT"]
    json_file = joinpath(output_dir, sys_name * ".json")
    h5_file = joinpath(output_dir, sys_name * "_time_series_storage.h5")
    meta_file = joinpath(output_dir, sys_name * "_metadata.json")
    
    json_size = filesize(json_file) / 1024
    h5_size = filesize(h5_file) / 1024
    meta_size = filesize(meta_file) / 1024
    total_size = (json_size + h5_size + meta_size) / 1024
    
    println("\n$sys_name:")
    println("  $(sys_name).json: $(round(json_size, digits=1)) KB")
    println("  $(sys_name)_time_series_storage.h5: $(round(h5_size, digits=1)) KB")
    println("  $(sys_name)_metadata.json: $(round(meta_size, digits=1)) KB")
    println("  Total: $(round(total_size, digits=1)) MB")
end

println("\n" * "="^70)
println("Build times:")
println("  sys_DA build: $(round(t_build_da, digits=1))s, serialize: $(round(t_serial_da, digits=1))s")
println("  sys_RT build: $(round(t_build_rt, digits=1))s, serialize: $(round(t_serial_rt, digits=1))s")
println("="^70)
