#pragma once

#include <GridKit/Model/Evaluator.hpp>

namespace GridKit
{
  /// Read an evaluator synchronously at solver output times.
  template <class ScalarT, typename IdxT>
  class Observer
  {
  public:
    using EvaluatorT = Model::Evaluator<ScalarT, IdxT>;
    using RealT      = typename EvaluatorT::RealT;

    /// The caller owns the model and must keep it alive for this observer.
    explicit Observer(const EvaluatorT* model)
      : model_(model)
    {
    }

    virtual ~Observer() = default;

    const EvaluatorT* getModel() const
    {
      return model_;
    }

    /// Read the synchronized solution at t. An event can produce two samples at the same time.
    virtual void observe(RealT t) = 0;

  protected:
    const EvaluatorT* const model_;
  };
} // namespace GridKit
