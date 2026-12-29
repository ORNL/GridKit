/**
 * @file Bus.hpp
 * @brief Declaration of an optimal power flow bus.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/Bus/BusData.hpp>
#include <GridKit/Model/OptimalPowerFlow/BusBase.hpp>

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
    class Bus final : public BusBase<scalar_type, index_type>
    {
      using BusBaseT   = BusBase<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename BusBaseT::RealT;
      using ModelDataT = BusData<RealT, IdxT>;

      using BusBaseT::g_;
      using BusBaseT::g_lower_;
      using BusBaseT::g_upper_;
      using BusBaseT::tag_;
      using BusBaseT::x_;
      using BusBaseT::x_lower_;
      using BusBaseT::x_upper_;

    public:
      using InternalVariablesT   = BusInternalVariables;
      using ExternalVariablesT   = Utilities::EmptyEnum;
      using InternalConstraintsT = BusInternalConstraints;
      using ExternalConstraintsT = Utilities::EmptyEnum;

      /// A port to the bus reads its voltage and contributes to its power balance, the constraints before `VM2`
      static constexpr IdxT NUM_SHARED_VARIABLES   = Utilities::enum_size<BusInternalVariables>();
      static constexpr IdxT NUM_SHARED_CONSTRAINTS = static_cast<IdxT>(BusInternalConstraints::VM2);

      explicit Bus(const ModelDataT& data);

      IdxT number() const override
      {
        return number_;
      }

      Model::ConfigurationChecks verify() const override;
      int                        allocate() override;
      int                        tagInequality() override;
      int                        initialize() override;

      int evaluateConstraints() override;
      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const;

      // Enzyme evaluates the full Lagrangian. This bus has no cost or external terms.
      static ScalarT objective(const ScalarT*, const ScalarT*)
      {
        return ScalarT{ZERO<RealT>};
      }

      static void externalConstraints(const ScalarT*, const ScalarT*, ScalarT*)
      {
      }

      /// Real voltage [p.u.]
      const ScalarT& Vr() const override
      {
        return x_.getData()[static_cast<size_t>(BusInternalVariables::VR)];
      }

      /// Imaginary voltage [p.u.]
      const ScalarT& Vi() const override
      {
        return x_.getData()[static_cast<size_t>(BusInternalVariables::VI)];
      }

    private:
      void initializeParameters(const ModelDataT& data);

      IdxT  number_;
      RealT Vmin_{ZERO<RealT>};
      RealT Vmax_{UNBOUNDED<RealT>};
      RealT G_{ZERO<RealT>};
      RealT B_{ZERO<RealT>};
      bool  reference_{false};
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
