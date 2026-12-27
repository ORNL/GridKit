# Linear algebra

| Operation | C++ type |
| --- | --- |
| Store states and residuals | {cpp:class}`GridKit::LinearAlgebra::Vector` |
| Perform vector operations | {cpp:class}`GridKit::LinearAlgebra::VectorHandler` |
| Append matrix entries by row and column | {cpp:class}`GridKit::LinearAlgebra::CooMatrix` |
| Store a matrix in compressed rows | {cpp:class}`GridKit::LinearAlgebra::CsrMatrix` |
| Solve a linear system | {cpp:class}`GridKit::LinearAlgebra::LinearSolver` |

## Memory

After writing through a vector's data pointer, call `setDataUpdated()`.
See the [microgrid example](systems.md#microgrid).

```{doxygenenum} GridKit::memory::MemorySpace
```
