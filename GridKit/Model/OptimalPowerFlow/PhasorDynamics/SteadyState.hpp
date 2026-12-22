/**
 * @file SteadyState.hpp
 * @brief Declaration of a PhasorDynamics system at steady state.
 */

#pragma once

#include <memory>

#include <GridKit/Model/OptimizationEvaluator.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /**
     * @brief PhasorDynamics system at steady state
     *
     * The constraints are the residuals of the system at zero derivatives. The
     * variables are its state, then the unconnected inputs that its
     * initialization sets. There is no objective.
     */
    class SteadyState final : public Model::OptimizationEvaluator<double, size_t>
    {
    public:
      using SystemT     = PhasorDynamics::SystemModel<double, size_t>;
      using SystemDataT = PhasorDynamics::SystemModelData<double, size_t>;

      explicit SteadyState(SystemDataT data);

      int allocate() override;
      int initialize() override;
      int evaluateConstraints() override;
      int evaluateJacobian() override;
      int evaluateHessian(double sigma) override;

      int tagInequality() override
      {
        return 0;
      }

      int evaluateObjective() override
      {
        return 0;
      }

      int evaluateGradient() override
      {
        return 0;
      }

      /// Give a variable its value
      void hold(size_t index, double value)
      {
        x_lower_.getData()[index] = value;
        x_upper_.getData()[index] = value;
      }

      /// PhasorDynamics system, at the point of the last evaluation
      SystemT& system()
      {
        return *system_;
      }

    private:
      std::unique_ptr<SystemT> system_;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
