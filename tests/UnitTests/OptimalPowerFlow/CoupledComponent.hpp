#pragma once

#include <cstddef>
#include <type_traits>

#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>

namespace GridKit
{
  namespace Testing
  {
    namespace OPF = GridKit::OptimalPowerFlow;

    /// One internal variable, equality, and inequality, coupled to one bus and one signal
    class CoupledComponent final : public OPF::Component<double, size_t>
    {
      using RealT = double;
      using IdxT  = size_t;

    public:
      enum class InternalVariables : size_t
      {
        X,
      };

      enum class ExternalVariables : size_t
      {
        VR,
        VI,
        S,
      };

      enum class InternalConstraints : size_t
      {
        C, ///< Equality
        D, ///< Inequality
      };

      enum class ExternalConstraints : size_t
      {
        DP,
        DQ,
      };

      enum class Buses : size_t
      {
        bus,
      };

      enum class SignalInputs : size_t
      {
        signal,
      };

      using InternalVariablesT   = InternalVariables;
      using ExternalVariablesT   = ExternalVariables;
      using InternalConstraintsT = InternalConstraints;
      using ExternalConstraintsT = ExternalConstraints;
      using BusesT               = Buses;
      using SignalInputsT        = SignalInputs;

      CoupledComponent()
        : Component(std::type_identity<CoupledComponent>{}, "coupled")
      {
      }

      Model::ConfigurationChecks verify() const override
      {
        return {};
      }

      int tagInequality() override
      {
        tag_[static_cast<size_t>(InternalConstraints::C)] = false;
        tag_[static_cast<size_t>(InternalConstraints::D)] = true;
        return 0;
      }

      int evaluateGradient() override;
      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] RealT objective(const RealT* x, const RealT* external) const override
      {
        return 0.5 * x[0] * x[0] + external[0] * external[2];
      }

      [[gnu::always_inline]] void internalConstraints(const RealT* x, const RealT* external, RealT* g) const override
      {
        g[0] = x[0] * external[0];
        g[1] = x[0] * x[0] + external[0] * external[2];
      }

      [[gnu::always_inline]] void externalConstraints(const RealT* x, const RealT* external, RealT* g) const override
      {
        g[0] = external[0] * external[2];
        g[1] = x[0] * external[2];
      }
    };
  } // namespace Testing
} // namespace GridKit
