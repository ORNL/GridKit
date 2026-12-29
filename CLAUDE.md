# GridKit guidelines for Claude

These rules come from the Developer Guidelines in [CONTRIBUTING.md](CONTRIBUTING.md)
and the checklist in [.github/pull_request_template.md](.github/pull_request_template.md).
Re-read CONTRIBUTING.md when in doubt; it is authoritative.

## Git workflow
- Main development branch is `develop`; branch feature work from it. Branch
  names: `<developer name>/<short_description>_dev` (features) or `_fix` (bug
  fixes), words separated by underscores.
- Merge only through GitHub pull requests; never push directly to `develop`
  or `main`. Rebase the feature branch on the target branch.
- Keep each PR narrowly scoped; put unrelated changes in separate PRs.
- Use `[skip ci]` in the commit message only for changes that cannot affect
  CI (e.g., comments only).
- Do not change style of existing code; new code follows the style below.

## Code style
- Run `clang-format -i` on every C++ file touched (`.clang-format` at root).
  A hook in `.claude/settings.json` does this automatically after edits.
- Allman braces; always use braces for `if`/`for`/`while`, no one-line bodies.
  Space after `if`/`for`/`while`. 2-space indent, no tabs.
- Spaces around binary operators and around `<<`. Use `"\n"`, not `std::endl`.
  Use the GridKit logger for output, never raw `std::cout`.
- Keep lines under 80 characters (never over 90); `clang-format` does not
  enforce this.
- `*` and `&` attach to the type: `double* x`, `int& n`.
- Naming:
  - local variables: `snake_case`; member variables: `snake_case_` (trailing
    underscore; not required for public members of plain data structs)
  - functions: `lowerCamelCase`; classes and enums: `UpperCamelCase`
  - constants and macros: `ALL_CAPS_WITH_UNDERSCORES`; constants used in more
    than one file go in `Constants.hpp`
  - enum elements: the physics symbol (e.g. `Vr`) or `ALL_CAPS` otherwise
  - template parameters: `snake_case_type`, declared with `typename`; inside
    classes alias them as `UpperCamelT` (`ScalarT`, `IdxT`, `RealT`), kept
    `private` unless other code must name them
  - type aliases use `using`, never `typedef`
- Member functions return `int` for error handling: 0 success, positive for
  warnings/recoverable errors, negative for irrecoverable errors.
- Everything lives in namespace `GridKit` (enums included).
- Include blocks, separated by blank lines: standard library, external
  dependencies, GridKit headers (`<GridKit/...>` with full path). Only
  component-local headers in a `.cpp` use `"..."`. One blank line between
  includes and code.
- Function declarations/calls go on one line; if broken, one parameter per
  line aligned with the first parameter.
- Each class/struct gets its own `.hpp` and `.cpp` with the same name.
  Files of standalone functions get a lowercase descriptive name.
- Terminology: "signal inlet", "signal outlet", "signal ports" (collectively);
  never "input port"/"output port".

## Documentation
- All comments are Doxygen, C-style (`/** ... */`), with Markdown.
- Document functions in the source file (`.cpp`), not the header. Minimum:
  `@brief`, `@param[in|out|in,out]`, `@tparam`, `@return`, `@pre`, `@post`.
- New test cases under `cases/` need a README (diagram, components used and
  counts, suitable events, other available model resolutions).

## Pull request checklist (every Claude contribution must satisfy this)
Before finishing a change or opening a PR, verify and report on each item:
1. All tests pass (build and run `ctest`).
2. Code compiles cleanly with `-Wall -Wpedantic -Wconversion -Wextra`
   (no new warnings).
3. New code follows the style guidelines above (clang-format clean).
4. New code has unit tests.
5. New code is documented (Doxygen).
6. Feature branch is rebased on the target branch.
7. [CHANGELOG.md](CHANGELOG.md) is updated (one line under the current
   release); if a minor part of a larger change already listed, say so in the
   PR.

Use the PR template headings (Description, Proposed changes, Checklist,
Further comments) for every PR description, and tick only the boxes that
were actually verified. Pre-commit (`.pre-commit-config.yaml`) must pass.
