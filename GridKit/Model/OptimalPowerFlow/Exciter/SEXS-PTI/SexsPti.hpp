/**
 * @file SexsPti.hpp
 * @brief Declaration of an optimal power flow SEXS-PTI exciter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Exciter
    {
      /// Internal variables of a `SexsPti`
      enum class SexsPtiInternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Reference voltage [p.u.]
      };

      /// External variables of a `SexsPti`, the voltage of its bus, then the field voltage of its machine
      enum class SexsPtiExternalVariables : size_t
      {
        VR,  ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
        VI,  ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
      };

      /// Internal constraints of a `SexsPti`, its steady-state equation first
      enum class SexsPtiInternalConstraints : size_t
      {
        REGULATOR, ///< Field voltage that the voltage error gives [p.u.]
        FIELD,     ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
      };

      /**
       * @brief SEXS-PTI exciter at steady state: the reference that the field
       * voltage of its machine requires
       */
      template <typename scalar_type, typename index_type>
      class SexsPti final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Exciter::SexsPtiData<RealT, IdxT>;
        using BusT       = Bus<scalar_type, index_type>;

        using ComponentT::g_lower_;
        using ComponentT::g_upper_;
        using ComponentT::tag_;
        using ComponentT::x_;

      public:
        using InternalVariablesT   = SexsPtiInternalVariables;
        using ExternalVariablesT   = SexsPtiExternalVariables;
        using InternalConstraintsT = SexsPtiInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Exciter::SexsPtiBuses::bus,
                                          PhasorDynamics::Exciter::SexsPtiSignalOutputs::efd};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{BusT::NUM_SHARED_VARIABLES, NUM_SIGNAL_VARIABLES<IdxT>};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{0, 0};

        explicit SexsPti(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;
        int evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        /// Reference voltage [p.u.]
        const ScalarT& Vref() const
        {
          return x_.getData()[static_cast<size_t>(SexsPtiInternalVariables::VREF)];
        }

      private:
        void initializeParameters(const ModelDataT& data);

        RealT K_{0};
        RealT Efdmax_{0};
        RealT Efdmin_{0};
      };
    } // namespace Exciter
  } // namespace OptimalPowerFlow
} // namespace GridKit
