/**
 * @file AdjointSimulation.hpp
 * @brief Objective of consecutive time intervals, with its gradient and Hessian.
 */

#pragma once

#include <memory>
#include <vector>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>

namespace AnalysisManager
{
  namespace Sundials
  {
    /**
     * @brief Objective of consecutive time intervals, each with its own model
     *
     * The models have the same variables and parameters, and differ for example
     * by an event. The states and their sensitivities pass through the intervals
     * forward, and the adjoint variables backward.
     */
    template <class ScalarT, typename IdxT>
    class AdjointSimulation
    {
    public:
      using EvaluatorT = GridKit::Model::Evaluator<ScalarT, IdxT>;
      using IdaT       = Ida<ScalarT, IdxT>;
      using RealT      = typename GridKit::ScalarTraits<ScalarT>::RealT;

      AdjointSimulation(RealT t0, RealT rel_tol, RealT abs_tol, IdxT max_steps);

      void addInterval(EvaluatorT& model, RealT tf);
      void evaluateObjective();
      void evaluateDerivatives();

      RealT objective() const
      {
        return objective_;
      }

      /// Gradient in the parameters of the models
      const std::vector<RealT>& gradient() const
      {
        return gradient_;
      }

      /// Lower triangle of the Hessian in the sensitivity parameters, row by row
      const std::vector<RealT>& hessian() const
      {
        return hessian_;
      }

    private:
      struct Interval
      {
        EvaluatorT*           model;
        RealT                 t0;
        RealT                 tf;
        IdxT                  stored_steps;
        std::unique_ptr<IdaT> ida;
      };

      void initialize(Interval& interval, const Interval* previous);
      void simulateForward(Interval& interval, const Interval* previous);

      static constexpr IdxT INITIAL_STORED_STEPS = 500;

      /// Small changes of the parameters change the number of steps by a few percent
      static constexpr RealT STORED_STEPS_FACTOR = 1.2;

      std::vector<Interval> intervals_;

      RealT t0_;
      RealT rel_tol_;
      RealT abs_tol_;
      IdxT  max_steps_;

      RealT              objective_{0.0};
      std::vector<RealT> gradient_;
      std::vector<RealT> hessian_;
    };
  } // namespace Sundials
} // namespace AnalysisManager
