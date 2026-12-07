
# Basic Sienna Example for SCIF Secure Computing

## 1. Overview & Background

This is a demonstration of the Sienna framework for power grid optimization and simulation, specifically designed for portability and security. The example runs a **2-day UC-ED (Unit Commitment and Economic Dispatch) simulation on the RTS-GMLC grid**.

**Key innovation**: Data is separated from the binary, enabling secure transfer to restricted computing environments (SCIF).

### 1a. What This Example Does

- Simulates 2 days of power system operations
- Runs 2 Unit Commitment (UC) optimization problems (daily)
- Runs 2×96 Economic Dispatch (ED) optimization problems (every 15 minutes)
- Uses open-source solvers: `HiGHS` (MILP) for UC, `Ipopt` (NLP) for ED
- Produces optimization results (HDF5 format)
- **Full version** also generates fuel cost plots (PNG); **slim version** (MVP) does not
- **On Kestrel CPU node with `--threads=auto`: ~8 minutes per run (slim version)**

### 1b. The Sienna Framework

Traditional approach downloads data at runtime. **New approach separates this into three stages**:

```
Workspace structure:
  ./
  ├── build_and_serialize.jl       (Stage 1: build systems)
  ├── run_RTS_UC-ED.jl             (Stage 2: run simulation)
  ├── serialized-inputs/           (Stage 1 output → Stage 2 input)
  │   ├── sys_DA.json              (~509 KB)
  │   ├── sys_DA_time_series_storage.h5   (~5.1 MB)
  │   ├── sys_DA_metadata.json     (~1.6 KB)
  │   ├── sys_RT.json              (variable)
  │   ├── sys_RT_time_series_storage.h5   (~57 MB)
  │   └── sys_RT_metadata.json     (~1.6 KB)
  └── results/                      (Stage 2 output)
      └── RTS-store/rts-test<k>/   (simulation HDF5 results - slim version, no plots)
          (Full version would also create RTS-plots/ with PNG plots)
```

---

## 3. Configuration: Slim vs Full Version

**This project uses a "slim" configuration for MVP (binary compilation)**:

### 3a. What is Slim and Why Graphics Were Removed

The slim version removes graphics-heavy packages to enable successful binary compilation with PackageCompiler.

**Removed packages**:
- `PowerGraphics` - plotting library (caused precompile failures in PackageCompiler)
- `PowerAnalytics` - analytics library  
- `PowerSystemCaseBuilder` - Stage 1 only dependency (bloats binary unnecessarily)

**Root cause of removal**: During binary sysimage compilation, graphics libraries (PowerGraphics, Colors, FixedPointNumbers, etc.) consistently failed precompilation due to complex transitive dependencies on rendering libraries not available in the PackageCompiler context. These failures blocked successful sysimage creation entirely.

**Result**: Smaller dependency tree, faster precompilation, **successful sysimage creation** (~1.1 GB).

### 3b. Project Files

- **Project-slim.toml**: Core dependencies only (active MVP configuration)
- **Project-full-backup.toml**: Original full configuration with graphics (for future enhancement)
- **Project.toml**: Symlinked to Project-slim.toml (current working configuration)

### 3c. MVP Trade-off: No Plots

The slim version runs **without generating PNG plots**. Simulation results are saved to HDF5 files only.

**Plotting can be added back later** by:
1. Running simulation on full environment (with PowerGraphics/PowerAnalytics) post-binary-delivery
2. Or post-processing HDF5 results on separate system with graphics libraries
3. Or recompiling binary with graphics if deployment site has graphics support

### 3d. Switch to Full Version

```bash
cp Project-full-backup.toml Project.toml
rm Manifest.toml
julia --project=. -e 'using Pkg; Pkg.resolve()'
```

Then re-run Stage 1 & 2 with plotting enabled (but binary compilation will fail unless graphics libraries are fixed).

---

**NOTE: All sections below (Stages 1-3, Tests, Deployment) use the SLIM version without plots.**

---

**Stage 1**: Build & Serialize (once on Kestrel)
```bash
julia --threads=auto --project=. build_and_serialize.jl
```
Outputs 6 serialized system files to `./serialized-inputs/`

**Stage 2**: Run Simulation (portable, no artifacts needed)
```bash
julia --threads=auto --project=. run_RTS_UC-ED.jl
```
Reads from `./serialized-inputs/`, writes results to `./results/`

**Note**: Relative path defaults only work when running from the secure-sienna directory. If running from elsewhere, use `--input-dir` and `--output-dir` with absolute or relative paths.

This allows the simulation binary to run on restricted systems without internet access or artifact downloads.

---

## 4. Installation

### 4a. Install Dependencies

#### 4a.1 Option: Use Existing Project.toml and Manifest.toml

On Kestrel, load Julia and instantiate dependencies:

```bash
module load julia
cd /path/to/secure-sienna
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.build()'
```

This installs all packages at the exact versions specified in `Manifest.toml`.

---

## 5. Stage 1: Build and Serialize Systems

### 5a. One-Time Build (Kestrel)

Run this script **once** to download RTS-GMLC data and serialize to files:

```bash
module load julia
cd /path/to/secure-sienna
julia --threads=auto --project=. build_and_serialize.jl 2>&1 | tee build-serialize.log
```

**Default output directory**: `./serialized-inputs/`

Creates 6 files (~63 MB total):
- `serialized-inputs/sys_DA` (JSON, ~509 KB)
- `serialized-inputs/sys_DA_time_series_storage.h5` (~5.1 MB)
- `serialized-inputs/sys_DA_metadata.json` (~1.6 KB)
- `serialized-inputs/sys_RT` (JSON, variable)
- `serialized-inputs/sys_RT_time_series_storage.h5` (~57 MB)
- `serialized-inputs/sys_RT_metadata.json` (~1.6 KB)

**Optional**: Specify custom output directory:
```bash
julia --threads=auto --project=. build_and_serialize.jl --output-dir /custom/path 2>&1 | tee build-serialize.log
```

**Expected Output**:

The script will display timing and file sizes at completion:

```
======================================================================
SERIALIZATION COMPLETE
======================================================================

sys_DA:
  sys_DA.json: 509.0 KB
  sys_DA_time_series_storage.h5: 5131.1 KB
  sys_DA_metadata.json: 1.6 KB
  Total: 5.0 MB

sys_RT:
  sys_RT.json: [varies] KB
  sys_RT_time_series_storage.h5: 57834.0 KB
  sys_RT_metadata.json: 1.6 KB
  Total: 56.5 MB

======================================================================
Build times:
  sys_DA build: 53.5s, serialize: 5.3s
  sys_RT build: 2.6s, serialize: 0.1s
======================================================================
```

If you see this output, serialization succeeded and the 6 files are ready for Stage 2.

## 6. Stage 2: Run Simulation from Serialized Systems

### 6a. Load and Execute

Load systems from the serialized files and run the 2-day UC-ED simulation:

```bash
module load julia
cd /path/to/secure-sienna
julia --threads=auto --project=. run_RTS_UC-ED.jl
```

**Capture console output to file** (recommended for QC validation):
```bash
julia --threads=auto --project=. run_RTS_UC-ED.jl 2>&1 | tee run-stage2-slim.log
```

The `tee` command prints to console AND saves to `run-stage2-slim.log`. This log file is required for later QC comparisons (objective values, timing, solver statistics).

By default (when running from secure-sienna directory), this reads from `./serialized-inputs/` (Stage 1 output) and writes to `./results/`.

**To run from a different directory**, specify both paths explicitly:
```bash
julia --threads=auto --project=. run_RTS_UC-ED.jl \
  --input-dir /absolute/path/to/serialized-inputs \
  --output-dir /absolute/path/to/results
```

**CLI Arguments** (optional, required if running outside secure-sienna directory):
- `--input-dir /path/to/systems` — directory containing serialized systems (default: `./serialized-inputs`)
- `--output-dir /path/to/output` — directory where results will be written (default: `./results`)

**Expected Input Files** (from Stage 1 output, default `./serialized-inputs/`):

Must contain these 6 files:
- `sys_DA` (JSON, ~509 KB) — Day-Ahead system topology
- `sys_DA_time_series_storage.h5` (~5.1 MB) — Day-Ahead timeseries data
- `sys_DA_metadata.json` (~1.6 KB) — Day-Ahead metadata
- `sys_RT` (JSON) — Real-Time system topology
- `sys_RT_time_series_storage.h5` (~57 MB) — Real-Time timeseries data
- `sys_RT_metadata.json` (~1.6 KB) — Real-Time metadata

If any file is missing, the script will error.

**Output** (default `./results/`):
- Simulation results in `results/RTS-store/rts-test<k>/` (HDF5 format, slim version has no plots)
- Log file in `results/RTS-store/rts-test<k>/simulation.log`

**Solver Output:**
When `julia --threads=auto` is used, HiGHS (Unit Commitment) and Ipopt (Economic Dispatch) print detailed solver logs to stdout including branch-and-bound iterations, objective values, and convergence statistics. This output is captured in the log file for QC analysis.

### 6b. Submit via Batch (sbatch)

Example batch script:

```bash
#!/bin/bash
#SBATCH --job-name=sienna
#SBATCH --partition=debug
#SBATCH --time=01:00:00
#SBATCH --account=hpcapps
#SBATCH --nodes=1
#SBATCH --threads-per-core=2

module load julia
cd /path/to/secure-sienna

# Stage 1: Build and serialize systems (one-time)
julia --threads=$1 --project=. build_and_serialize.jl 2>&1 | tee build-serialize.log

# Stage 2: Run simulation (reads from ./serialized-inputs, writes to ./results)
julia --threads=$1 --project=. run_RTS_UC-ED_slim.jl 2>&1 | tee run-stage2-slim.log
```

Submit:
```bash
sbatch run_benchmarks.sh auto
```

---

## 7. Verification & Testing

### 7a. Verify Correctness

After running `run_RTS_UC-ED_slim.jl`, check:

1. **Script completes without errors**: Console output shows timing summary at the end
2. **Results directory created**: `RTS-store/rts-test*/` contains simulation HDF5 data
3. **Log file created**: `RTS-store/rts-test*/simulation.log` with timing metadata
4. **Expected runtimes**:
   - Build & serialize: ~60 seconds
   - Simulation (slim): ~8 minutes

---

### 7b. Files in This Directory

| File | Purpose |
|------|---------|
| `build_and_serialize.jl` | Build systems from artifacts, serialize to JSON/HDF5 |
| `run_RTS_UC-ED.jl` | Load serialized systems, run UC-ED simulation |
| `compile_to_binary.jl` | Compile run_RTS_UC-ED.jl to standalone executable with PackageCompiler |
| `run_RTS_UC-ED_old.jl` | Original version (artifact-based) for reference |
| `Project.toml` | Julia project dependencies |
| `Manifest.toml` | Locked package versions |
| `setup.jl` | Manual environment setup (if needed) |
| `cleanup.sh` | Remove previous run results |
| `README_old.md` | Original documentation (artifact-based approach) |

---

## 8. Technical Details

### 8a. Serialized System Format

Both Day-Ahead and Real-Time systems are serialized. **Total: 6 files**

**Day-Ahead system** (3 files):
1. `sys_DA` (JSON, ~509 KB) — Grid topology (buses, generators, branches)
2. `sys_DA_time_series_storage.h5` (HDF5, ~5.1 MB) — Timeseries data (full year cached)
3. `sys_DA_metadata.json` (JSON, ~1.6 KB) — System metadata

**Real-Time system** (3 files):
1. `sys_RT` (JSON) — Grid topology (buses, generators, branches)
2. `sys_RT_time_series_storage.h5` (HDF5, ~57 MB) — Timeseries data (full year cached)
3. `sys_RT_metadata.json` (JSON, ~1.6 KB) — System metadata

PowerSimulations automatically loads what it needs from HDF5; full year is cached but only 2 days are used in the simulation.

### 8b. Versions

- Julia: 1.12.5+
- PowerSystems: 5.7
- PowerSimulations: 0.32.4
- HiGHS: 1.22.2
- Ipopt: 1.14.1

---

## 9. Stage 3: Binary Compilation

These serialized systems enable standalone binary compilation via `PackageCompiler.jl`, allowing deployment to SCIF servers without Julia installation or internet access.

### 9a. Overview

The binary compilation workflow creates a single executable (~400-500 MB) that:
- Includes Julia runtime and all dependencies
- Runs without Julia installation on target machine
- Accepts the same `--input-dir` and `--output-dir` CLI arguments
- Launches in seconds (no JIT startup overhead)

### 9b. Prerequisites

First, ensure PackageCompiler is available (it may not be in Manifest.toml):

```bash
module load julia
cd /path/to/secure-sienna
julia --project=. -e 'using Pkg; Pkg.add("PackageCompiler")'
```

### 9c. Build the Executable

Run the compilation script:

```bash
module load julia
cd /path/to/secure-sienna
julia --threads=auto --project=. compile_to_binary.jl 2>&1 | tee compile-slim.log
```

**Output**:
- Standalone executable: `./sienna-rts-uc-ed`
- Size: ~400-500 MB
- Compilation time: ~30-60 seconds on Kestrel (depends on system load)
- Log file: `compile-slim.log` (for reference/debugging)

**Optional**: Specify output filename with `--output-file`:
```bash
julia --project=. compile_to_binary.jl --output-file /path/to/sienna-rts-uc-ed
```

### 9d. Run the Executable

On any Linux machine (with or without Julia):

```bash
./sienna-rts-uc-ed --input-dir /path/to/systems --output-dir /path/to/output 2>&1 | tee binary-test.log
```

The binary runs identically to the Julia script but with no JIT warmup delay. The `tee` command captures output for later QC analysis.

### 9e. Example: Full Workflow on Kestrel

Complete development and deployment pipeline:

```bash
module load julia
cd /path/to/secure-sienna

# Stage 1: Build and serialize systems (~60s)
julia --threads=auto --project=. build_and_serialize.jl 2>&1 | tee build-serialize.log
# Output: ./serialized-inputs/sys_DA, sys_RT, plus HDF5 files

# Stage 2: Run simulation from serialized data (~8 min)
# Use this to test modifications to simulation logic before compiling
julia --threads=auto --project=. run_RTS_UC-ED_slim.jl 2>&1 | tee run-stage2-slim.log
# Output: ./results/RTS-store/rts-test-<k>/
# This allows testing code changes to run_RTS_UC-ED_slim.jl before binary compilation

# Stage 3: Compile to binary (~30-60s)
# Once simulation logic is validated, create standalone binary
julia --project=. compile_to_binary.jl 2>&1 | tee compile-slim.log
# Output: ./sienna-rts-uc-ed (executable) + sienna-rts-uc-ed.so (sysimage)

# Stage 3b: Test binary execution (~8 min)
# Verify binary produces identical results to Stage 2
./sienna-rts-uc-ed --input-dir ./serialized-inputs --output-dir ./results 2>&1 | tee binary-test.log
# Output: ./results/RTS-store/rts-test-<k>/ (should match Stage 2 output)

# QC: Compare Julia script vs binary execution
julia ./validate_julia_vs_binary.jl 2>&1 | tee validation-report.log
# Output: Comparison report with timing, file structure, and solver objective values
```

**Important**: All Stage 1-3b commands use `2>&1 | tee <log.log>` to capture console output. These log files are required for QC validation (timing comparison, solver objective matching, etc.).

**Future workflow variations**:
- Modify `run_RTS_UC-ED_slim.jl` to change simulation days, add new CLI arguments, change device models, etc.
- Test modifications via Stage 2 (quick iteration with Julia)
- Once validated, recompile binary for SCIF deployment

---

## 10. Binary vs Non-Binary Testing and Comparison

The workflow was validated through three complete test runs on Kestrel (RHEL9 CPU nodes):

### 10a. Stage 2: Julia Script Execution (Non-Binary Baseline)

**Command**: `julia --threads=auto --project=. run_RTS_UC-ED_slim.jl 2>&1 | tee run-stage2-slim.log`

**Runtime**: 477.9 seconds (8.0 minutes)
- Systems loaded: 24.5 s
- Build simulation: 111.0 s
- Execute simulation: 325.5 s

**Output**: Results written to `results/RTS-store/rts-test-9/`
- Simulation status: **Optimal Solution Found**
- Directory structure: `data_store/`, `logs/`, `problems/`, `recorder/`, `results/`, `simulation_files/`

**Verification**: Console output shows timing summary, solver convergence messages (HiGHS/Ipopt), and final results saved to HDF5 store. Log file captured for later QC analysis.

### 10b. Stage 3b: Binary Execution Test

**Command**: `./sienna-rts-uc-ed --input-dir ./serialized-inputs --output-dir ./results 2>&1 | tee binary-test.log`

**Runtime**: 412.2 seconds (6.9 minutes)
- Systems loaded: 11.2 s
- Build simulation: 75.0 s
- Execute simulation: 316.1 s

**Output**: Results written to `results/RTS-store/rts-test-10/`
- Simulation status: **Optimal Solution Found**
- Directory structure: **Identical to Stage 2** (`data_store/`, `logs/`, `problems/`, `recorder/`, `results/`, `simulation_files/`)

**Verification**: Binary produces identical output to Julia script. Log file captured for QC comparison.

### 10c. Quality Assurance (QA) Validation

After completing Stages 2 and 3b, run the automated comparison script:

```bash
julia ./validate_julia_vs_binary.jl 2>&1 | tee validation-report.log
```

**QA Checks Performed**:

1. **Directory Structure Match**
   - Verify both runs create identical subdirectories
   - Confirm `data_store/`, `logs/`, `problems/`, `recorder/`, `results/`, `simulation_files/` all present

2. **File Integrity**
   - Total file counts match (9 files expected in each run)
   - HDF5 result file sizes within tolerance (allows for metadata variations)

3. **Execution Timing Comparison**
   - Extract timing from `run-stage2-slim.log` and `binary-test.log`
   - Compare: Systems load, Build, Execute, and Total runtimes
   - Absolute differences in seconds and percentage

4. **Solver Objective Values** (Correctness validation)
   - **UC (Unit Commitment)**: 4 HiGHS solver objectives extracted (2 days × DA/RT variants)
   - **ED (Economic Dispatch)**: ~192 Ipopt solver objectives extracted (all 15-min timesteps)
   - Sample ED objectives throughout 2-day simulation: hour 0, 12, 24, 36, 48
   - Verify objectives match bit-for-bit between script and binary
   - Report: max/min/mean/std deviation of all differences

**QA Results (October 28, 2026 Test Run)**:

```
Directory Structure:          ✓ Match
File Count:                   ✓ Match (9 files)
HDF5 Result Size:             ✓ Match (33.7 MB, <0.0004% diff)

Timing Comparison:
  Systems Load:    24.5 s (Julia) vs 11.2 s (Binary) → -13.3 s (-54.3%)
  Build:          111.0 s (Julia) vs  75.0 s (Binary) → -36.0 s (-32.4%)
  Execute:        325.5 s (Julia) vs 316.1 s (Binary) →  -9.4 s  (-2.9%)
  Total:          477.9 s (Julia) vs 412.2 s (Binary) → -65.7 s (-13.7%)

Solver Objectives:
  UC Objectives (4 solves):     0 max diff (bit-for-bit identical)
  ED Objectives (sampled):      0 max diff (bit-for-bit identical)
  Status:                       ✓ Bit-for-bit identical (< 1e-14 machine precision)
```

**Conclusion**: Binary produces **identical results** to Julia script with **13.7% performance improvement**.

### 10d. Analysis

1. **Correctness**: Both script and binary achieve "Optimal Solution Found" with identical results. Solver objectives (UC and ED) match to machine precision across the entire 2-day simulation.

2. **Performance**: Binary is **65.7 seconds (13.7%) faster** due to:
   - Precompiled sysimage (eliminates JIT startup and initial compilation)
   - Faster module loading (no compilation on startup)
   - Direct executable reduces parsing overhead

3. **Data portability**: Both use identical input format (serialized JSON/HDF5 from Stage 1), proving the binary can run in disconnected environments.

4. **Reproducibility**: Same simulation inputs produce **bit-for-bit identical results** across Julia and binary execution, confirming:
   - No numerical instability or floating-point divergence
   - Deterministic solvers (HiGHS, Ipopt)
   - Reliable for deployment in restricted environments

---

## 11. SCIF Deployment Package

### 11a. Compilation Environment

**Binary compiled on**:
- **Operating System**: RHEL 9 (Red Hat Enterprise Linux)
- **System**: Kestrel CPU compute node
- **Julia**: 1.12.5+ (via `module load julia`)
- **Architecture**: x86_64
- **Date**: October 27, 2026

**Compatibility**: The binary is optimized for RHEL9 systems. Other Linux distributions (Ubuntu 22.04+, CentOS 7+, Rocky Linux 9) should work but are not explicitly tested.

### 11b. Files Required for SCIF Deployment

The minimal deployment package consists of:

```
sienna-rts-uc-ed-deploy/
├── sienna-rts-uc-ed              (executable wrapper script, 274 B)
├── sienna-rts-uc-ed.so           (Julia sysimage + runtime, 1.1 GB)
├── verify_binary_run.sh          (quick sanity check, bash only)
└── serialized-inputs/            (portable system data, 63 MB)
    ├── sys_DA                    (JSON, 509 KB)
    ├── sys_DA_metadata.json      (JSON, 1.6 KB)
    ├── sys_DA_time_series_storage.h5    (HDF5, 5.1 MB)
    ├── sys_RT                    (JSON, variable)
    ├── sys_RT_metadata.json      (JSON, 1.6 KB)
    └── sys_RT_time_series_storage.h5    (HDF5, 57 MB)
```

**Total size**: ~1.17 GB (1.1 GB binary + 63 MB data + scripts)

### 11c. Files NOT Required

Do NOT transfer:
- `Project.toml`, `Manifest.toml` (embedded in sysimage)
- `build_and_serialize.jl` (only needed on Kestrel with internet)
- `compile_to_binary.jl` (compilation script, not needed at runtime)
- `run_RTS_UC-ED_slim.jl` (embedded in binary)
- Julia installation or any source code

### 11d. Deployment Tarball

**Ready to use**: `sienna-rts-uc-ed-deploy.tar.gz` (263 MB, compressed)

Contains everything needed:
- `sienna-rts-uc-ed` (wrapper script)
- `sienna-rts-uc-ed.so` (sysimage, 1.1 GB)
- `verify_binary_run.sh` (quick sanity check)
- `serialized-inputs/` (all 6 system files, 63 MB)

### 11e. How to Run on SCIF

**No Julia installation required**. Run binary with log capture (tee is important for verification):

```bash
mkdir -p ./results

# IMPORTANT: Use tee to capture log for verification
./sienna-rts-uc-ed --input-dir ./serialized-inputs --output-dir ./results 2>&1 | tee run-scif.log
```

**Expected output**:
- Simulation results in `./results/RTS-store/rts-test-<k>/`
- Runtime: ~7 minutes (varies by system)
- Final message: "Optimal Solution Found"

### 11f. Quick Sanity Check (MVP)

After simulation completes, verify binary execution with a simple bash check:

```bash
bash verify_binary_run.sh run-scif.log
```

**What it checks**:
- ✓ Simulation completed ("Simulation results saved" message in log)
- ✓ Optimal solution reached
- ✓ Expected solver counts (2 UC, 192 ED solves)

**Expected output**:
```
=== Binary Execution Verification ===

✓ Simulation completed
  Results: ./results/RTS-store/rts-test-<k>

✓ Solver status: Optimal Solution Found

✓ Solver counts correct
  UC: 2, ED: 192

✓ Binary execution looks good
```

**If verification fails**:
- Check `run-scif.log` for error messages
- Verify `serialized-inputs/` has all 6 files
- Ensure sufficient disk space (~1 GB for output)
- Confirm RHEL9 or similar Linux

---

## 12. Future: Container Integration

For even more portability, wrap the binary and serialized data in a container:

```dockerfile
FROM ubuntu:22.04
COPY sienna-rts-uc-ed /app/
COPY systems/ /data/systems/
WORKDIR /app
ENTRYPOINT ["./sienna-rts-uc-ed"]
```

Build and run:
```bash
docker build -t sienna-rts .
docker run -v /path/to/output:/results sienna-rts --input-dir /data/systems --output-dir /results
```

---

## 13. Licensing

Sienna is open-source. See [Sienna GitHub repository](https://github.com/NREL-Sienna) for licensing details.


