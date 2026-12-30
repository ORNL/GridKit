/**
 * @file Svsmo4.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SVSMO4 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO4/Svsmo4Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Svsmo4`.
      enum class Svsmo4InternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Voltage measurement state
        X2,    ///< \f$x_2\f$ Voltage regulator integrator (component base)
        X3,    ///< \f$x_3\f$ Converter current demand (component base)
        X4,    ///< \f$x_4\f$ Slow reset integrator
        X5,    ///< \f$x_5\f$ Transient gain reduction state
        VF,    ///< \f$V_F\f$ Filtered voltage
        IQCMD, ///< \f$I_Q^\mathrm{cmd}\f$ Reactive current command of the plant (system base)
        SC,    ///< \f$s_C\f$ Capacitor switched in
        SL,    ///< \f$s_L\f$ Reactor switched in
        SP,    ///< \f$s_P\f$ Converter blocked
        XP,    ///< \f$x_P\f$ Normalized timer of the PLL recovery
        SD,    ///< \f$s_D\f$ Voltage outside the deadband
        XD,    ///< \f$x_D\f$ Normalized timer of the voltage deadband
        XOV,   ///< \f$x_\mathrm{OV}\f$ Normalized timer of the overvoltage trip
        S,     ///< \f$s\f$ Trip command
        IT,    ///< \f$I_t\f$ Total reactive current demand (component base)
      };

      /// External variables of a `Svsmo4`.
      enum class Svsmo4ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        IAUX, ///< \f$I_\mathrm{aux}\f$ Reactive current of the controlled plant on system base
        VR,   ///< \f$V_r\f$ Terminal voltage, real component
        VI,   ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      /// Coupling terms of a `Svsmo4`.
      enum class Svsmo4CouplingTerms : size_t
      {
        IR,      ///< \f$I_r\f$ Current into the bus, real component (system base)
        II,      ///< \f$I_i\f$ Current into the bus, imaginary component (system base)
        QBRANCH, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus
      };

      /**
       * @brief SVSMO4 is the WECC generic model of a hybrid STATCOM: a voltage-source converter with one thyristor switched capacitor and one thyristor switched reactor.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Svsmo4 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::in_service_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Svsmo4Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Svsmo4, Svsmo4Data>;

        static constexpr auto X1    = static_cast<size_t>(Svsmo4InternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(Svsmo4InternalVariables::X2);
        static constexpr auto X3    = static_cast<size_t>(Svsmo4InternalVariables::X3);
        static constexpr auto X4    = static_cast<size_t>(Svsmo4InternalVariables::X4);
        static constexpr auto X5    = static_cast<size_t>(Svsmo4InternalVariables::X5);
        static constexpr auto VF    = static_cast<size_t>(Svsmo4InternalVariables::VF);
        static constexpr auto IQCMD = static_cast<size_t>(Svsmo4InternalVariables::IQCMD);
        static constexpr auto SC    = static_cast<size_t>(Svsmo4InternalVariables::SC);
        static constexpr auto SL    = static_cast<size_t>(Svsmo4InternalVariables::SL);
        static constexpr auto SP    = static_cast<size_t>(Svsmo4InternalVariables::SP);
        static constexpr auto XP    = static_cast<size_t>(Svsmo4InternalVariables::XP);
        static constexpr auto SD    = static_cast<size_t>(Svsmo4InternalVariables::SD);
        static constexpr auto XD    = static_cast<size_t>(Svsmo4InternalVariables::XD);
        static constexpr auto XOV   = static_cast<size_t>(Svsmo4InternalVariables::XOV);
        static constexpr auto S     = static_cast<size_t>(Svsmo4InternalVariables::S);
        static constexpr auto IT    = static_cast<size_t>(Svsmo4InternalVariables::IT);

        static constexpr auto VREF = static_cast<size_t>(Svsmo4ExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(Svsmo4ExternalVariables::VS);
        static constexpr auto IAUX = static_cast<size_t>(Svsmo4ExternalVariables::IAUX);
        static constexpr auto VR   = static_cast<size_t>(Svsmo4ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Svsmo4ExternalVariables::VI);

        static constexpr auto IR      = static_cast<size_t>(Svsmo4CouplingTerms::IR);
        static constexpr auto II      = static_cast<size_t>(Svsmo4CouplingTerms::II);
        static constexpr auto QBRANCH = static_cast<size_t>(Svsmo4CouplingTerms::QBRANCH);

      public:
        static constexpr const auto& manifest = SVSMO4_MANIFEST;

        explicit Svsmo4(const ModelDataT& data);
        ~Svsmo4() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        void scatter() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT                                         powerBase() const;
        __attribute__((always_inline)) inline ScalarT terminalVoltage(ScalarT vr, ScalarT vi) const;
        __attribute__((always_inline)) inline ScalarT beyond(ScalarT v, RealT limit, RealT mask) const;
        __attribute__((always_inline)) inline ScalarT timer(ScalarT x, ScalarT p, RealT time) const;
        __attribute__((always_inline)) inline ScalarT bandError(ScalarT it) const;
        __attribute__((always_inline)) inline ScalarT voltageError(ScalarT vm, ScalarT vref, ScalarT vs, ScalarT it, ScalarT x4, ScalarT sd) const;
        __attribute__((always_inline)) inline ScalarT capacitorCurrent(ScalarT ec, ScalarT vf, ScalarT sc) const;
        __attribute__((always_inline)) inline ScalarT reactorCurrent(ScalarT ec, ScalarT sl) const;

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT iqcmd_{ZERO<RealT>};
        RealT iaux_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT tsc_{ZERO<RealT>};
        RealT tsr_{ZERO<RealT>};
        RealT MVASTAT_{static_cast<RealT>(100.0)};
        bool  Flag1_{false};
        IdxT  Flag2_{0};
        RealT Tc1_{ZERO<RealT>};
        RealT Tb1_{static_cast<RealT>(0.02)};
        RealT Kp_{ZERO<RealT>};
        RealT Ki_{static_cast<RealT>(100.0)};
        RealT vemax_{static_cast<RealT>(0.2)};
        RealT vemin_{static_cast<RealT>(-0.2)};
        RealT Imaxc_{ONE<RealT>};
        RealT dbd_{ZERO<RealT>};
        RealT Kdbd_{static_cast<RealT>(5.0)};
        RealT Tdbd_{static_cast<RealT>(0.1)};
        RealT Kpr_{ZERO<RealT>};
        RealT Kir_{static_cast<RealT>(0.01)};
        RealT Idbd_{static_cast<RealT>(0.5)};
        RealT Vrmax_{static_cast<RealT>(0.05)};
        RealT Vrmin_{static_cast<RealT>(-0.05)};
        RealT UV_{static_cast<RealT>(0.3)};
        RealT OV_{static_cast<RealT>(1.2)};
        RealT Ttrip_{ONE<RealT>};
        RealT Tplld_{static_cast<RealT>(0.1)};
        RealT Icin_{static_cast<RealT>(0.5)};
        RealT Icout_{static_cast<RealT>(-0.2)};
        RealT Ilin_{static_cast<RealT>(-0.5)};
        RealT Ilout_{static_cast<RealT>(0.2)};
        RealT Xc1_{static_cast<RealT>(0.02)};
        RealT Xc2_{static_cast<RealT>(0.02)};
        RealT Xc3_{static_cast<RealT>(0.02)};
        RealT Vc1_{static_cast<RealT>(1.05)};
        RealT Vc2_{static_cast<RealT>(0.95)};
        RealT Tc2_{ZERO<RealT>};
        RealT Tb2_{static_cast<RealT>(0.02)};
        RealT To_{static_cast<RealT>(0.01)};
        RealT Tfltr_{static_cast<RealT>(0.02)};
        RealT Tcom_{static_cast<RealT>(0.1)};
        RealT Qtsc_{static_cast<RealT>(50.0)};
        RealT Qtsr_{static_cast<RealT>(-50.0)};
        RealT Vrefmin_{static_cast<RealT>(0.8)};
        RealT Vrefmax_{static_cast<RealT>(1.2)};

        /// Derived from the parameters and the initial operating point
        RealT bc_{ZERO<RealT>};
        RealT bl_{ZERO<RealT>};
        RealT ic_mid_{ZERO<RealT>};
        RealT il_mid_{ZERO<RealT>};
        RealT ic_half_{ZERO<RealT>};
        RealT il_half_{ZERO<RealT>};
        RealT sign_on_{ZERO<RealT>};
        RealT nl_on_{ZERO<RealT>};
        RealT slow_on_{ZERO<RealT>};
        RealT m_uv_{ZERO<RealT>};
        RealT m_ov_{ZERO<RealT>};
        RealT m_dbd_{ZERO<RealT>};
        RealT h1_{ZERO<RealT>};
        RealT h2_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
