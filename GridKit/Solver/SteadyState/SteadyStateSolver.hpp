#pragma once

#include <GridKit/Model/Evaluator.hpp>

namespace AnalysisManager
{
  template <typename scalar_type, typename index_type>
  class SteadyStateSolver
  {
  private:
    using ScalarT = scalar_type;
    using IdxT    = index_type;

  public:
    SteadyStateSolver(GridKit::Model::Evaluator<ScalarT, IdxT>* model)
      : model_(model)
    {
    }

    virtual ~SteadyStateSolver()
    {
    }

    GridKit::Model::Evaluator<ScalarT, IdxT>* getModel()
    {
      return model_;
    }

    virtual void setTolerance(ScalarT tol) = 0;

  protected:
    GridKit::Model::Evaluator<ScalarT, IdxT>* model_;
  };

} // namespace AnalysisManager
