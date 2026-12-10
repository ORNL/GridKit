// Simulates ThreeBusClassical and checks the output against the reference. Call from a
// folder with the solver, case, state and reference files.
import { readFileSync } from 'node:fs';
import DynamicSimulation from 'gridkit-wasm';

const solverFile = 'ThreeBusClassical.solver.json';
const { system_model_file, state_file, reference_file } = JSON.parse(readFileSync(solverFile, 'utf8'));

// noExitRuntime returns from main instead of ending Node
const simulation = await DynamicSimulation({ noExitRuntime: true });
simulation.FS.mkdir('reference');
for (const file of [solverFile, system_model_file, state_file, reference_file])
  simulation.FS.writeFile(file, readFileSync(file));

// Nonzero if the output misses the reference
process.exitCode = simulation.callMain([solverFile]);
