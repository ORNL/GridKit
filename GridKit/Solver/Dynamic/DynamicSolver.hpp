
#pragma once

#include <algorithm>
#include <stdexcept>
#include <vector>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Observer/Observer.hpp>

namespace AnalysisManager
{
  template <class ScalarT, typename IdxT>
  class DynamicSolver
  {
  public:
    using EvaluatorT = GridKit::Model::Evaluator<ScalarT, IdxT>;
    using ObserverT  = GridKit::Observer<ScalarT, IdxT>;
    using RealT      = typename EvaluatorT::RealT;

    DynamicSolver(EvaluatorT* model)
      : model_(model)
    {
    }

    virtual ~DynamicSolver()
    {
    }

    EvaluatorT* getModel()
    {
      return model_;
    }

    void setTolerance(ScalarT rel_tol)
    {
      setTolerance(rel_tol, 0);
    }

    virtual void setTolerance(ScalarT rel_tol, ScalarT abs_tol_override) = 0;
    virtual void setMaxSteps(IdxT msa)                                   = 0;

    /**
     * @brief Register a caller-owned observer of this solver's model.
     *
     * Remove the observer before destroying it. After model reallocation,
     * refresh any cached state pointers before resuming integration.
     * Do not change registrations or reenter the solver during observation.
     *
     * @throws std::invalid_argument if the observer uses a different model.
     */
    void addObserver(ObserverT& observer)
    {
      if (observer.getModel() != model_)
      {
        throw std::invalid_argument("Observer and solver use different models");
      }
      if (std::find(observers_.begin(), observers_.end(), &observer) == observers_.end())
      {
        observers_.push_back(&observer);
      }
    }

    void removeObserver(ObserverT& observer)
    {
      std::erase(observers_, &observer);
    }

    bool observing() const
    {
      return !observers_.empty();
    }

  protected:
    /// Notify observers after synchronizing the model at output time t.
    void notifyObservers(RealT t) const
    {
      for (auto* observer : observers_)
      {
        observer->observe(t);
      }
    }

    EvaluatorT* model_;

  private:
    std::vector<ObserverT*> observers_;
  };

} // namespace AnalysisManager
