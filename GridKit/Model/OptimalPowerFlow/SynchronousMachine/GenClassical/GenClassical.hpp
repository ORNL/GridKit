/**
 * @file GenClassical.hpp
 * @brief Declaration of an optimal power flow classical machine.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Internal variables of a `GenClassical`
    enum class GenClassicalInternalVariables : size_t
    {
      IR,  ///< \f$I_\mathrm{r}\f$ Real current into the bus on the machine base [p.u.]
      II,  ///< \f$I_\mathrm{i}\f$ Imaginary current into the bus on the machine base [p.u.]
      PM,  ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
      EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
    };

    /// External variables of a `GenClassical`, the voltage of its bus
    enum class GenClassicalExternalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// Internal constraints of a `GenClassical`, its steady-state equations first
    enum class GenClassicalInternalConstraints : size_t
    {
      MECHANICAL, ///< Mechanical power that the terminal current requires [p.u.]
      FIELD,      ///< Field voltage that the terminal current requires [p.u.]
      IM2,        ///< \f$I_\mathrm{r}^2 + I_\mathrm{i}^2\f$ Squared current magnitude [p.u.]
    };

    /// External constraint contributions of a `GenClassical`, the power into its bus
    enum class GenClassicalExternalConstraints : size_t
    {
      DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
      DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
    };

    /**
     * @brief Classical synchronous machine at steady state: the mechanical
     * power and field voltage that its terminal current requires
     */
    template <typename scalar_type, typename index_type>
    class GenClassical final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = PhasorDynamics::GenClassicalData<RealT, IdxT>;
      using BusT       = Bus<scalar_type, index_type>;

      using ComponentT::g_upper_;
      using ComponentT::tag_;
      using ComponentT::x_;
      using ComponentT::x_lower_;
      using ComponentT::x_upper_;

    public:
      using InternalVariablesT   = GenClassicalInternalVariables;
      using ExternalVariablesT   = GenClassicalExternalVariables;
      using InternalConstraintsT = GenClassicalInternalConstraints;
      using ExternalConstraintsT = GenClassicalExternalConstraints;

      /// PhasorDynamics ports it connects, in port order
      static constexpr std::tuple PORTS{PhasorDynamics::GenClassicalBuses::bus};

      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
          BusT::NUM_SHARED_VARIABLES};
      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{
          BusT::NUM_SHARED_CONSTRAINTS};

      /// PhasorDynamics signals it gives, each with the internal variable that gives it
      static constexpr std::tuple SIGNALS{std::pair{PhasorDynamics::GenClassicalSignalInputs::pmech, GenClassicalInternalVariables::PM},
                                          std::pair{PhasorDynamics::GenClassicalSignalInputs::efd, GenClassicalInternalVariables::EFD}};

      explicit GenClassical(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        tagInequality() override;
      int                        initialize() override;

      int evaluateGradient() override;
      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] ScalarT objective(const ScalarT* x, const ScalarT* external) const override;
      [[gnu::always_inline]] void    internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;
      [[gnu::always_inline]] void    externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

      /// Real current into the bus on the system base [p.u.]
      ScalarT Ir() const
      {
        return this->toSystemBase(x_.getData()[static_cast<size_t>(GenClassicalInternalVariables::IR)]);
      }

      /// Imaginary current into the bus on the system base [p.u.]
      ScalarT Ii() const
      {
        return this->toSystemBase(x_.getData()[static_cast<size_t>(GenClassicalInternalVariables::II)]);
      }

      /// Mechanical power on the system base [p.u.]
      const ScalarT& Pm() const
      {
        return x_.getData()[static_cast<size_t>(GenClassicalInternalVariables::PM)];
      }

      /// Field voltage [p.u.]
      const ScalarT& Efd() const
      {
        return x_.getData()[static_cast<size_t>(GenClassicalInternalVariables::EFD)];
      }

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();

      /// Placeholder current magnitude limit on the machine base [p.u.]
      static constexpr RealT IMAX{1.0};

      RealT Ra_{0.0};
      RealT Xdp_{0.2};
      RealT mva_{100.0};
      bool  in_service_{true};

      RealT u_{ONE<RealT>}; ///< Service status as a factor
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
