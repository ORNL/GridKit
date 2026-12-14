# WebAssembly

Build `DynamicSimulation` with Emscripten and run all PhasorDynamics
validation cases against their reference solutions using Node.js.

From the repository root:

```bash
git submodule update --init third-party/
docker build --platform linux/amd64 -f buildsystem/wasm/Dockerfile -o build/wasm .
```

Run a study with Node.js 24:

```bash
node build/wasm/DynamicSimulation.js path/to/study.solver.json
```
