# WebAssembly

Builds `DynamicSimulation` as the `gridkit-wasm` npm package. From the
repository root, with the third-party submodules checked out:

```bash
docker build --platform linux/amd64 -f buildsystem/wasm/Dockerfile -o build/wasm .
```

Install it in a Node project with `npm install /path/to/GridKit/build/wasm`.
[example.mjs](example.mjs) simulates ThreeBusClassical and checks the output
against the reference. The `test` target installs the package and calls the
example:

```bash
docker build --platform linux/amd64 -f buildsystem/wasm/Dockerfile --target test .
```
