/**
 * @file AdjointSimulation.cpp
 * @brief Objective of consecutive time intervals, with its gradient and Hessian.
 */

#include <cmath>

#include <GridKit/Solver/Dynamic/AdjointSimulation.hpp>

namespace AnalysisManager
{
  namespace Sundials
  {
    /**
     * @param[in] t0 - Initial time
     * @param[in] rel_tol - Relative tolerance of the variables and integrals
     * @param[in] abs_tol - Absolute tolerance, or zero for that of the model
     * @param[in] max_steps - Largest number of steps in an interval
     */
    template <class ScalarT, typename IdxT>
    AdjointSimulation<ScalarT, IdxT>::AdjointSimulation(RealT t0, RealT rel_tol, RealT abs_tol, IdxT max_steps)
      : t0_(t0),
        rel_tol_(rel_tol),
        abs_tol_(abs_tol),
        max_steps_(max_steps)
    {
    }

    /**
     * @brief Add an interval from the end of the last one to `tf`
     *
     * @pre The model is allocated, has an objective, and has its sensitivity
     * parameters set.
     */
    template <class ScalarT, typename IdxT>
    void AdjointSimulation<ScalarT, IdxT>::addInterval(EvaluatorT& model, RealT tf)
    {
      auto ida = std::make_unique<IdaT>(&model);
      ida->setTolerance(rel_tol_, abs_tol_);
      ida->setQuadratureTolerance(rel_tol_, abs_tol_);
      ida->setBackwardTolerance(rel_tol_, abs_tol_);
      ida->setBackwardQuadratureTolerance(rel_tol_, abs_tol_);
      ida->setMaxSteps(max_steps_);
      ida->setBackwardMaxSteps(max_steps_);
      ida->configureSimulation();
      if (model.sizeSensitivity() > 0)
      {
        ida->configureSensitivity();
      }
      ida->configureAdjoint();
      ida->configureQuadrature();
      ida->saveInitialCondition();

      intervals_.push_back({&model, t0_, tf, INITIAL_STORED_STEPS, std::move(ida)});
      t0_ = tf;
    }

    /**
     * @brief Simulate the intervals and integrate the objective
     */
    template <class ScalarT, typename IdxT>
    void AdjointSimulation<ScalarT, IdxT>::evaluateObjective()
    {
      objective_               = 0.0;
      const Interval* previous = nullptr;
      for (auto& interval : intervals_)
      {
        initialize(interval, previous);
        interval.ida->runSimulationQuadrature(interval.tf);
        objective_ += interval.ida->getIntegral()[0];
        previous    = &interval;
      }
    }

    /**
     * @brief Simulate the sensitivities forward and the adjoint variables
     * backward, and integrate the objective, its gradient and its Hessian
     */
    template <class ScalarT, typename IdxT>
    void AdjointSimulation<ScalarT, IdxT>::evaluateDerivatives()
    {
      objective_               = 0.0;
      const Interval* previous = nullptr;
      for (auto& interval : intervals_)
      {
        // IDA must store all steps for the sensitivities, and reserves their memory
        do
        {
          simulateForward(interval, previous);
          const auto num_steps  = static_cast<RealT>(interval.ida->getStats().num_steps_);
          interval.stored_steps = static_cast<IdxT>(std::ceil(STORED_STEPS_FACTOR * num_steps));
        } while (interval.ida->getNumCheckpoints() > 0);
        objective_ += interval.ida->getIntegral()[0];
        previous    = &interval;
      }

      auto&      last         = intervals_.back();
      const auto num_params   = static_cast<size_t>(last.model->sizeParams());
      const auto num_selected = static_cast<size_t>(last.model->sizeSensitivity());
      gradient_.assign(num_params, 0.0);
      hessian_.assign(num_selected * (num_selected + 1) / 2, 0.0);

      const Interval* next = nullptr;
      for (auto interval = intervals_.rbegin(); interval != intervals_.rend(); ++interval)
      {
        if (next != nullptr)
        {
          interval->model->yB().copyFromExternal(next->model->yB());
          interval->model->ypB().copyFromExternal(next->model->ypB());
          interval->model->initializeSensitivity();
        }
        interval->ida->initializeBackwardSimulation(interval->tf, next == nullptr);
        interval->ida->runBackwardSimulation(interval->t0);

        const RealT* integral = interval->ida->getAdjointIntegral();
        for (auto& value : gradient_)
        {
          value += *integral++;
        }
        for (auto& value : hessian_)
        {
          value += *integral++;
        }
        next = &*interval;
      }

      for (auto& interval : intervals_)
      {
        interval.ida->deleteAdjoint();
      }
    }

    /**
     * @brief Start from the end of the previous interval, or else from the state
     * at addInterval(), which does not depend on later parameters
     */
    template <class ScalarT, typename IdxT>
    void AdjointSimulation<ScalarT, IdxT>::initialize(Interval& interval, const Interval* previous)
    {
      if (previous != nullptr)
      {
        interval.ida->setInitialCondition(*previous->ida);
      }
      else
      {
        interval.ida->getSavedInitialCondition();
      }
      interval.ida->initializeSimulation(interval.t0);
      interval.ida->initializeQuadrature();
    }

    /**
     * @brief Simulate an interval forward and store its steps
     */
    template <class ScalarT, typename IdxT>
    void AdjointSimulation<ScalarT, IdxT>::simulateForward(Interval& interval, const Interval* previous)
    {
      interval.ida->deleteAdjoint();
      interval.ida->initializeAdjoint(interval.stored_steps);
      initialize(interval, previous);
      interval.ida->runForwardSimulation(interval.tf);
    }

    template class AdjointSimulation<sunrealtype, long int>;
    template class AdjointSimulation<sunrealtype, size_t>;

  } // namespace Sundials
} // namespace AnalysisManager
