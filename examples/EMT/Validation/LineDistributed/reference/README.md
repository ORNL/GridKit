# PSCAD references

Each solver has a matching PSCAD 5.1 project under its study's `reference/`.
Copy the `.pscx` and its adjacent `<project>.*.yz` files together to a Windows
folder. Open the project and run it. The Main page plots voltages in kV
and currents in kA. The CSV files use seconds, volts and amperes.

## Models

- The frequency-dependent phase model fits its own characteristic admittance
  and propagation from the same unfitted series impedance and shunt
  admittance as GridKit. Each file supplies every fourth frequency from
  the 1,201-point sweep plus an interpolated 60 Hz point, in Ω/m and S/m.
  This compares the fits and time-domain solvers. Both share the geometry
  and electromagnetic parameter calculation.
- The lossless cases use a 300 Ω Bergeron line with a 300 µs delay.
  PSCAD's line constants log flags the rounded velocity of
  300000000.0003 m/s. The π ladders use explicit inductors and capacitors.
- Pulses and surges use a controlled Norton source. The AC cases use a
  345 kV source behind 25 Ω. PSCAD uses a 5 mΩ closed breaker and 1 GΩ
  open resistance. GridKit uses ideal switches. The fault path is 8 Ω.
  PSCAD runs six 60 Hz cycles before the fault study's time origin.
  GridKit starts from the loaded steady state.

## Comparison

The PSCAD reporting interval equals `dt_monitor`. No trace is shifted to
align a peak. At a jump PSCAD reports the right limit and the GridKit CSV
reader takes the first row, the left limit. The comparison omits the
exact discontinuity time and retains both neighbours. This includes
successive 300 µs arrivals for ideal delays. Continuous surge starts,
π-ladder voltages and the fault opening command remain in the comparison.

`TransientSimulation` checks the compact voltage references. They keep a
regular grid, extrema, steep fronts and switching intervals. The plotter
compares currents separately. Both terminal currents point from sending
to receiving end. They are `i_c1 - i_inc1` and `i_inc2 - i_c2` in GridKit.
The ladder uses terminal KCL. The fault current has its own meter.
`Iref` records the source command and is excluded from current errors.

The [results](../errors.csv) give the maximum absolute difference divided
by the largest absolute PSCAD value, and the L2 norm of the difference
divided by the PSCAD L2 norm. Both use all compared channels of the same
quantity. The plots show selected PSCAD markers and the errors on the full
monitor grid.

## Regenerate

The saved cases and CSVs suffice for [CTest](../README.md#run). To rebuild
the inputs, use Python 3.11+, NumPy, SciPy, OpenLine `56c405a` and
GridWorkbench `0a86edc`. From the GridKit root run

```sh
export OPENLINE="$HOME/openline" PYTHONPATH="$HOME/GridWorkbench" OPENBLAS_NUM_THREADS=1
python3 cases/EMT/LineDistributed/generate.py
```

With GridParse `8fe8d0d` in the Windows Python environment, PSCAD 5.1 and
GFortran 13.2, run these commands from the same checkout in PowerShell.
Each script also accepts project names such as `Pulse345 FaultABC`.
The simulator uses a temporary local copy. Pass `--work D:\` to select
another Windows build location.

```powershell
$ref = "examples/EMT/Validation/LineDistributed/reference"
python "$ref/generate.py"
python "$ref/simulate.py"
python "$ref/export.py"
```

Recordings, line constants logs and extracted arrays stay in
`build/examples/EMT/Validation/LineDistributed/pscad/<project>/`.
Run the [GridKit tests](../README.md#run) after exporting, then refresh
the full comparisons and the original waveform plots with Matplotlib.

```sh
python3 examples/EMT/Validation/plot.py --full
python3 examples/EMT/Validation/LineDistributed/plot.py
```
