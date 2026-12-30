/**
 * @file EvaluationView.hpp
 * @brief Evaluate a model directly on solver-owned trial vectors.
 */
#pragma once
#include <cstddef>
#include <functional>

namespace GridKit::Model
{
  /// A local array with an optional prefix of remote entries, stored separately.
  template <typename ScalarT>
  struct TrialVector
  {
    TrialVector(ScalarT* values, ScalarT* remote = nullptr, size_t count = 0)
      : owned(values), ghost(remote), ghosts(count)
    {
    }

    ScalarT& operator[](size_t i) const
    {
      return i < ghosts ? ghost[i] : owned[i - ghosts];
    }

    ScalarT* owned;
    ScalarT* ghost;
    size_t   ghosts;
  };

  /// The caller owns the arrays. A call writes every entry and keeps no bindings.
  /// The CSR pattern stays fixed for the lifetime of the configured solver.
  template <typename ScalarT>
  struct EvaluationView
  {
    virtual int evaluateRootsAt(TrialVector<const ScalarT> y, ScalarT* roots)                                                                       = 0;
    virtual ~EvaluationView()                                                                                                                       = default;
    /// Complete any pending input exchange before the first read of a remote entry.
    virtual int evaluateResidualAt(TrialVector<ScalarT> y, TrialVector<ScalarT> yp, TrialVector<ScalarT> f, const std::function<void()>& wait = {}) = 0;
    virtual int evaluateJacobianAt(TrialVector<ScalarT> y, TrialVector<ScalarT> yp, ScalarT* values)                                                = 0;
  };
} // namespace GridKit::Model
