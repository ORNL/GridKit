/**
 * @file Genrou.hpp
 * @brief Declaration of an optimal power flow round-rotor machine.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Internal variables of a `Genrou`
    enum class GenrouInternalVariables : size_t
    {
      IR,   ///< \f$I_\mathrm{r}\f$ Real current into the bus on the machine base [p.u.]
      II,   ///< \f$I_\mathrm{i}\f$ Imaginary current into the bus on the machine base [p.u.]
      PM,   ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
      EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
      KSAT, ///< \f$k_\mathrm{sat}\f$ Saturation coefficient [p.u.]
    };

    /// External variables of a `Genrou`, the voltage of its bus
    enum class GenrouExternalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// Internal constraints of a `Genrou`, its steady-state equations first
    enum class GenrouInternalConstraints : size_t
    {
      MECHANICAL, ///< Mechanical power that the terminal current requires [p.u.]
      FIELD,      ///< Field voltage that the terminal current requires [p.u.]
      SATURATION, ///< Saturation coefficient of the sub-transient flux [p.u.]
      IM2,        ///< \f$I_\mathrm{r}^2 + I_\mathrm{i}^2\f$ Squared current magnitude [p.u.]
    };

    /// External constraint contributions of a `Genrou`, the power into its bus
    enum class GenrouExternalConstraints : size_t
    {
      DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
      DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
    };

    /**
     * @brief Round-rotor synchronous machine at steady state: the mechanical
     * power and field voltage that its terminal current requires
     */
    template <typename scalar_type, typename index_type>
    class Genrou final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = PhasorDynamics::GenrouData<RealT, IdxT>;
      using BusT       = Bus<scalar_type, index_type>;

      using ComponentT::g_upper_;
      using ComponentT::tag_;
      using ComponentT::x_;
      using ComponentT::x_lower_;
      using ComponentT::x_upper_;

    public:
      using InternalVariablesT   = GenrouInternalVariables;
      using ExternalVariablesT   = GenrouExternalVariables;
      using InternalConstraintsT = GenrouInternalConstraints;
      using ExternalConstraintsT = GenrouExternalConstraints;

      /// PhasorDynamics ports it connects, in port order
      static constexpr std::tuple PORTS{PhasorDynamics::GenrouBuses::bus};

      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
          BusT::NUM_SHARED_VARIABLES};
      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{
          BusT::NUM_SHARED_CONSTRAINTS};

      /// PhasorDynamics signals it gives, each with the internal variable that gives it
      static constexpr std::tuple SIGNALS{std::pair{PhasorDynamics::GenrouSignalInputs::pmech, GenrouInternalVariables::PM},
                                          std::pair{PhasorDynamics::GenrouSignalInputs::efd, GenrouInternalVariables::EFD}};

      explicit Genrou(const ModelDataT& data);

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
        return this->toSystemBase(x_.getData()[static_cast<size_t>(GenrouInternalVariables::IR)]);
      }

      /// Imaginary current into the bus on the system base [p.u.]
      ScalarT Ii() const
      {
        return this->toSystemBase(x_.getData()[static_cast<size_t>(GenrouInternalVariables::II)]);
      }

      /// Mechanical power on the system base [p.u.]
      const ScalarT& Pm() const
      {
        return x_.getData()[static_cast<size_t>(GenrouInternalVariables::PM)];
      }

      /// Field voltage [p.u.]
      const ScalarT& Efd() const
      {
        return x_.getData()[static_cast<size_t>(GenrouInternalVariables::EFD)];
      }

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();

      /// Flux of the `S12` saturation factor [p.u.]
      static constexpr RealT S12_FLUX{1.2};

      /// Placeholder current magnitude limit on the machine base [p.u.]
      static constexpr RealT IMAX{1.0};

      RealT Ra_{0.0};
      RealT Xd_{2.1};
      RealT Xdpp_{0.18};
      RealT Xq_{0.5};
      RealT Xqpp_{0.18};
      RealT Xl_{0.15};
      RealT S10_{0.0};
      RealT S12_{0.0};
      RealT mva_{100.0};
      bool  in_service_{true};

      RealT SA_{ZERO<RealT>};
      RealT SB_{ZERO<RealT>};
      RealT Xqd_{ZERO<RealT>};
      RealT u_{ONE<RealT>}; ///< Service status as a factor
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
