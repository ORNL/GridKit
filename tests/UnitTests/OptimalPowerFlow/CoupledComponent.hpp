#pragma once

#include <array>
#include <cstddef>
#include <type_traits>

#include <GridKit/Model/OptimalPowerFlow/BusBaseImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>

namespace GridKit
{
  namespace Testing
  {
    namespace OPF = GridKit::OptimalPowerFlow;

    /// A governor that reads speed and supplies mechanical power without a bus port.
    class TestGovernor final : public OPF::Component<double, size_t>
    {
    public:
      enum class Inputs : size_t
      {
        speed,
      };

      enum class Outputs : size_t
      {
        pmech,
      };

      using DataT                = OPF::ComponentData<double,
                                                      size_t,
                                                      Utilities::EmptyEnum,
                                                      Utilities::EmptyEnum,
                                                      Inputs,
                                                      Outputs>;
      using InternalVariablesT   = Outputs;
      using ExternalVariablesT   = Inputs;
      using InternalConstraintsT = Outputs;
      using ExternalConstraintsT = Utilities::EmptyEnum;
      using SignalInputPortsT    = Inputs;

      static constexpr std::array<size_t, 0> NUM_PORT_VARIABLES{};
      static constexpr std::array<size_t, 0> NUM_PORT_CONSTRAINTS{};

      explicit TestGovernor(const DataT& data)
        : Component(std::type_identity<TestGovernor>{}, data.id)
      {
        setSignalInputs(signal_ports_);
      }

      Signals::SignalPorts<double, DataT>& getPorts()
      {
        return signal_ports_;
      }

      Model::ConfigurationChecks verify() const override
      {
        return {};
      }

      int allocate() override
      {
        linkOutput(signal_ports_.out[Outputs::pmech], 0);
        return 0;
      }

      int evaluateJacobian() override;

      [[gnu::always_inline]] void internalConstraints(const double* x,
                                                      const double* external,
                                                      double*       g) const override
      {
        g[0] = x[0] + 2.0 * external[0] - 1.0;
      }

    private:
      Signals::SignalPorts<double, DataT> signal_ports_;
    };

    /// Bus with two variables and two equality constraints for components to
    /// read and add to
    class EqualityOwner final : public OPF::BusBase<double, size_t>
    {
      using RealT = double;
      using IdxT  = size_t;

    public:
      enum class Variables : size_t
      {
        A,
        B,
      };

      enum class Constraints : size_t
      {
        A,
        B,
      };

      using InternalVariablesT   = Variables;
      using InternalConstraintsT = Constraints;

      static constexpr IdxT NUM_SHARED_VARIABLES =
          Utilities::enum_size<InternalVariablesT>();
      static constexpr IdxT NUM_SHARED_CONSTRAINTS =
          Utilities::enum_size<InternalConstraintsT>();

      /// Number of the only owner in a test system
      static constexpr IdxT NUMBER{1};

      EqualityOwner()
        : BusBase(std::type_identity<EqualityOwner>{}, "owner")
      {
      }

      IdxT number() const override
      {
        return NUMBER;
      }

      const RealT& Vr() const override
      {
        return x_.getData()[static_cast<IdxT>(Variables::A)];
      }

      const RealT& Vi() const override
      {
        return x_.getData()[static_cast<IdxT>(Variables::B)];
      }

      Model::ConfigurationChecks verify() const override
      {
        return {};
      }

      int evaluateConstraints() override
      {
        RealT* g = g_.getData();
        g[0]     = 10.0;
        g[1]     = -10.0;
        return g_.setDataUpdated();
      }
    };

    /// One internal variable, equality, and inequality, coupled to an owner at three ports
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
        Y, ///< Read at port 0
        Z, ///< Read at port 1
      };

      enum class InternalConstraints : size_t
      {
        C, ///< Equality
        D, ///< Inequality
      };

      enum class ExternalConstraints : size_t
      {
        C0, ///< Added at port 0
        C2, ///< Added at port 2
      };

      using InternalVariablesT   = InternalVariables;
      using ExternalVariablesT   = ExternalVariables;
      using InternalConstraintsT = InternalConstraints;
      using ExternalConstraintsT = ExternalConstraints;

      static constexpr std::array<IdxT, 3> NUM_PORT_VARIABLES{1, 1, 0};
      static constexpr std::array<IdxT, 3> NUM_PORT_CONSTRAINTS{1, 0, 1};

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
        return 0.5 * x[0] * x[0] + external[0] * external[1];
      }

      [[gnu::always_inline]] void internalConstraints(const RealT* x, const RealT* external, RealT* g) const override
      {
        g[0] = x[0] * external[0];
        g[1] = x[0] * x[0] + external[0] * external[1];
      }

      [[gnu::always_inline]] void externalConstraints(const RealT* x, const RealT* external, RealT* g) const override
      {
        g[0] = external[0] * external[1];
        g[1] = x[0] * external[1];
      }
    };
  } // namespace Testing
} // namespace GridKit
