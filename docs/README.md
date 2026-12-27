# GridKit Documentation

## Build the Sphinx site

Read the Docs runs Doxygen before Sphinx as configured in `.readthedocs.yaml`.
With Doxygen installed and a Python environment active, run these commands
from the repository root.

```sh
python -m pip install -r docs/requirements.txt
cd docs
doxygen Doxyfile
cd ..
python -m sphinx -W -b html docs docs/_build/html
```

Open `docs/_build/html/index.html`. Regenerate the XML after changing
C++ declarations or Doxygen comments.

## Add a component

1. Create the model's Markdown page beside its implementation. Use
   **Monitors** for the list of values the component can report.
2. Include that page from a MyST wrapper under `docs/GridKit/Model/`
   and add the wrapper to its parent's `toctree`. The same tree supplies
   the component list on the family page.
3. Link to a real example and the C++ class when available. See
   [GENROU](./GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/README.md).

```md
## C++ reference

{cpp:class}`GridKit::PhasorDynamics::Genrou`
```

## Maintain the reference

- [File formats](./formats/index.md) links the case, state, solver and
  partition specifications. The source files stay with their readers.
- [C++ API](./api.md) covers tasks that span multiple classes. Use
  `literalinclude` to show code directly from a working application.
- The [symbol index](./api/symbols.md) lists C++ types. During the build,
  `docs/_ext/gridkit_api.py` reads the Doxygen index and writes a Breathe
  page for each public type in a header. Nested types stay with the
  enclosing class. Document free functions beside the task that uses them.

`docs/xml/`, `docs/_cpp/` and `docs/_build/` are generated directories.

## Standalone Doxygen HTML

The CMake target builds standalone Doxygen HTML under the build directory.

```sh
cmake --build build -t GridKitDocs
```
