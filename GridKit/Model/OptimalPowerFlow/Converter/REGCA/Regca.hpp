/**
 * @file Regca.hpp
 * @brief Declaration of an optimal power flow REGCA converter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/RegcaData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Converter
    {
      /// Internal variables of a `Regca`
      enum class RegcaInternalVariables : size_t
      {
        IR,    ///< \f$I_\mathrm{r}\f$ Real current into the bus on the component base [p.u.]
        II,    ///< \f$I_\mathrm{i}\f$ Imaginary current into the bus on the component base [p.u.]
        VT,    ///< \f$V_T\f$ Terminal voltage magnitude [p.u.]
        PBR,   ///< \f$P^\mathrm{br}\f$ Branch active power on the system base [p.u.]
        QBR,   ///< \f$Q^\mathrm{br}\f$ Branch reactive power on the system base [p.u.]
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on the system base [p.u.]
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command on the system base [p.u.]
        IRBR,  ///< \f$I_\mathrm{r}^\mathrm{br}\f$ Branch real current on the system base [p.u.]
        IIBR,  ///< \f$I_\mathrm{i}^\mathrm{br}\f$ Branch imaginary current on the system base [p.u.]
      };

      /// External variables of a `Regca`, the voltage of its bus
      enum class RegcaExternalVariables : size_t
      {
        VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
        VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
      };

      /// Internal constraints of a `Regca`, its steady-state equations first
      enum class RegcaInternalConstraints : size_t
      {
        VOLTAGE,           ///< Terminal voltage magnitude of the bus voltage [p.u.]
        ACTIVE_POWER,      ///< Branch active power of the terminal current [p.u.]
        REACTIVE_POWER,    ///< Branch reactive power of the terminal current [p.u.]
        ACTIVE_CURRENT,    ///< Active-current command that the branch power requires [p.u.]
        REACTIVE_CURRENT,  ///< Reactive-current command that the branch power requires [p.u.]
        REAL_CURRENT,      ///< Branch real current of the terminal current [p.u.]
        IMAGINARY_CURRENT, ///< Branch imaginary current of the terminal current [p.u.]
        IM2,               ///< \f$I_\mathrm{r}^2 + I_\mathrm{i}^2\f$ Squared current magnitude [p.u.]
      };

      /// External constraint contributions of a `Regca`, the power into its bus
      enum class RegcaExternalConstraints : size_t
      {
        DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
        DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
      };

      /**
       * @brief REGCA converter at steady state: the current commands that its
       * terminal current requires
       */
      template <typename scalar_type, typename index_type>
      class Regca final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Converter::RegcaData<RealT, IdxT>;
        using BusT       = Bus<scalar_type, index_type>;

        using ComponentT::g_upper_;
        using ComponentT::tag_;
        using ComponentT::x_;
        using ComponentT::x_lower_;
        using ComponentT::x_upper_;

      public:
        using InternalVariablesT   = RegcaInternalVariables;
        using ExternalVariablesT   = RegcaExternalVariables;
        using InternalConstraintsT = RegcaInternalConstraints;
        using ExternalConstraintsT = RegcaExternalConstraints;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Converter::RegcaBuses::bus};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
            BusT::NUM_SHARED_VARIABLES};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{
            BusT::NUM_SHARED_CONSTRAINTS};

        /// PhasorDynamics signals it gives, each with the internal variable that gives it
        static constexpr std::tuple SIGNALS{std::pair{PhasorDynamics::Converter::RegcaSignalInputs::ipcmd, RegcaInternalVariables::IPCMD},
                                            std::pair{PhasorDynamics::Converter::RegcaSignalInputs::iqcmd, RegcaInternalVariables::IQCMD},
                                            std::pair{PhasorDynamics::Converter::RegcaSignalOutputs::pbranch, RegcaInternalVariables::PBR},
                                            std::pair{PhasorDynamics::Converter::RegcaSignalOutputs::qbranch, RegcaInternalVariables::QBR},
                                            std::pair{PhasorDynamics::Converter::RegcaSignalOutputs::ir, RegcaInternalVariables::IRBR},
                                            std::pair{PhasorDynamics::Converter::RegcaSignalOutputs::ii, RegcaInternalVariables::IIBR}};

        explicit Regca(const ModelDataT& data);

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
          return this->toSystemBase(x_.getData()[static_cast<size_t>(RegcaInternalVariables::IR)]);
        }

        /// Imaginary current into the bus on the system base [p.u.]
        ScalarT Ii() const
        {
          return this->toSystemBase(x_.getData()[static_cast<size_t>(RegcaInternalVariables::II)]);
        }

        /// Active-current command on the system base [p.u.]
        const ScalarT& Ipcmd() const
        {
          return x_.getData()[static_cast<size_t>(RegcaInternalVariables::IPCMD)];
        }

        /// Reactive-current command on the system base [p.u.]
        const ScalarT& Iqcmd() const
        {
          return x_.getData()[static_cast<size_t>(RegcaInternalVariables::IQCMD)];
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        /// Placeholder current magnitude limit on the component base [p.u.]
        static constexpr RealT IMAX{1.0};

        RealT mva_{0};
        bool  sL_{false};
        RealT IL1_{0};
        RealT VL1_{0};
        RealT VA1_{0};
        RealT Vhvmax_{0};
        bool  in_service_{true};

        RealT u_{ONE<RealT>}; ///< Service status as a factor
      };
    } // namespace Converter
  } // namespace OptimalPowerFlow
} // namespace GridKit
