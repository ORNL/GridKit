/**
 * @file Bus.hpp
 * @brief Declaration of an optimal power flow bus.
 */

#pragma once

#include <cstddef>
#include <stdexcept>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/BusData.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Internal variables of a `Bus`
    enum class BusInternalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// Internal constraints of a `Bus`, its power balance first
    enum class BusInternalConstraints : size_t
    {
      P,   ///< Active power balance [p.u.]
      Q,   ///< Reactive power balance [p.u.]
      VM2, ///< \f$V_\mathrm{r}^2 + V_\mathrm{i}^2\f$ Squared voltage magnitude [p.u.]
    };

    /**
     * @brief Bus voltage in Cartesian coordinates, power balance, and shunt
     * admittance to ground
     */
    template <typename scalar_type, typename index_type>
    class Bus final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = BusData<RealT, IdxT>;

      using ComponentT::g_lower_;
      using ComponentT::g_upper_;
      using ComponentT::tag_;
      using ComponentT::x_;
      using ComponentT::x_lower_;
      using ComponentT::x_upper_;

    public:
      using InternalVariablesT   = BusInternalVariables;
      using ExternalVariablesT   = Utilities::EmptyEnum;
      using InternalConstraintsT = BusInternalConstraints;
      using ExternalConstraintsT = Utilities::EmptyEnum;
      using BusesT               = Utilities::EmptyEnum;
      using SignalInputsT        = Utilities::EmptyEnum;

      explicit Bus(const ModelDataT& data);

      IdxT number() const
      {
        return number_;
      }

      /// An infinite bus exchanges power freely at a specified voltage.
      bool infinite() const
      {
        return infinite_;
      }

      /// Voltage, for the devices at the bus to read
      Model::Signal<IdxT> voltage() const
      {
        return this->internalSignal(static_cast<IdxT>(BusInternalVariables::VR), NUM_BUS_VARIABLES);
      }

      /// First constraint of the power balance, for the devices at the bus to add to
      IdxT balance() const
      {
        return this->constraintIndex(static_cast<IdxT>(BusInternalConstraints::P));
      }

      Model::ConfigurationChecks verify() const override;
      int                        tagInequality() override;
      int                        initialize() override;

      void setFlatStart()
      {
        x_.getData()[static_cast<IdxT>(BusInternalVariables::VR)] = ONE<RealT>;
        x_.getData()[static_cast<IdxT>(BusInternalVariables::VI)] = ZERO<RealT>;
      }

      int evaluateGradient() override;
      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

      /// Real voltage [p.u.]
      const ScalarT& Vr() const
      {
        return x_.getData()[static_cast<size_t>(BusInternalVariables::VR)];
      }

      /// Imaginary voltage [p.u.]
      const ScalarT& Vi() const
      {
        return x_.getData()[static_cast<size_t>(BusInternalVariables::VI)];
      }

      /// Real and imaginary current into the bus for a power injection [p.u.]
      std::pair<ScalarT, ScalarT> current(const ScalarT& P, const ScalarT& Q) const
      {
        const ScalarT v2 = Vr() * Vr() + Vi() * Vi();
        if (v2 == ZERO<RealT>)
        {
          throw std::invalid_argument(this->id() + ": cannot compute current at zero voltage");
        }
        return {(P * Vr() + Q * Vi()) / v2, (P * Vi() - Q * Vr()) / v2};
      }

    private:
      void initializeParameters(const ModelDataT& data);

      IdxT  number_;
      RealT Vmin_{ZERO<RealT>};
      RealT Vmax_{UNBOUNDED<RealT>};
      RealT G_{ZERO<RealT>};
      RealT B_{ZERO<RealT>};
      bool  reference_{false};
      bool  infinite_{false};
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
