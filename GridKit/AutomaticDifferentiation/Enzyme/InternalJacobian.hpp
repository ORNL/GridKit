#pragma once

#include <array>
#include <type_traits>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/ModelWrappers.hpp>
#include <GridKit/Constants.hpp>

namespace GridKit::Enzyme::Sparse
{
  /// Trace the local dependencies once. Seed y and yp together since IDA
  /// needs their weighted sum in the same column.
  template <class ModelT>
  void internalPattern(ModelT* model, std::vector<std::vector<size_t>>& pattern, const double* y, const double* yp, const double* wb, const double* ws, size_t n, size_t buses, size_t signals)
  {
    using Variable = DependencyTracking::Variable;
    std::vector<Variable> state(n), derivative(n), bus(buses), signal(signals), residual(n);
    for (size_t i = 0; i < n; ++i)
    {
      state[i]      = Variable(y[i], i);
      derivative[i] = Variable(yp[i], i);
    }
    for (size_t i = 0; i < buses; ++i)
      bus[i] = Variable(wb[i], n + i);
    for (size_t i = 0; i < signals; ++i)
      signal[i] = Variable(ws[i], n + buses + i);
    model->evaluateInternalResidual(state.data(), derivative.data(), bus.data(), signal.data(), residual.data());
    pattern.resize(n + buses + signals);
    for (size_t i = 0; i < n; ++i)
      for (const auto& entry : residual[i].getDependencies())
        pattern[entry.first].push_back(i);
  }

  /// Enzyme forward derivatives for switched kernels. Only the first call
  /// discovers the pattern. All subsequent calls update those same entries.
  template <size_t N, size_t S, size_t B, class ModelT, class IdxT>
  void internalJacobian(ModelT* model, std::vector<std::vector<size_t>>& pattern, const double* y, const double* yp, const double* wb, const double* ws, double alpha, const IdxT* residual, const IdxT* state, const std::type_identity_t<IdxT>* bus, const IdxT* signal, IdxT* rows, IdxT* cols, double* values, IdxT& nnz, size_t n = N, size_t signals = S)
  {
    using Wrapper = ModelWrapper<ModelT, MemberFunctions::InternalResidualWithSignal>;
    if (pattern.empty())
      internalPattern(model, pattern, y, yp, wb, ws, n, B, signals);
    std::array<double, N> dy{}, dyp{}, df{}, f{};
    std::array<double, S> ds{};
    std::array<double, B> db{};
    for (size_t j = 0; j < n + B + signals; ++j)
    {
      if (j >= n && j < n + B && bus == nullptr)
        continue;
      const auto col = j < n ? state[j] : j < n + B ? bus[j - n]
                                                    : signal[j - n - B];
      if (col == INVALID_INDEX<IdxT> || pattern[j].empty())
        continue;
      auto& seed = j < n ? dy[j] : j < n + B ? db[j - n]
                                             : ds[j - n - B];
      seed       = 1;
      if (j < n)
        dyp[j] = alpha;
      __enzyme_fwddiff<void>((void*) Wrapper::eval, enzyme_const, model, enzyme_dup, y, dy.data(), enzyme_dup, yp, dyp.data(), enzyme_dup, wb, db.data(), enzyme_dup, ws, ds.data(), enzyme_dup, f.data(), df.data());
      seed = 0;
      if (j < n)
        dyp[j] = 0;
      for (const size_t i : pattern[j])
      {
        rows[nnz]     = residual[i];
        cols[nnz]     = col;
        values[nnz++] = df[i];
      }
    }
  }
} // namespace GridKit::Enzyme::Sparse
