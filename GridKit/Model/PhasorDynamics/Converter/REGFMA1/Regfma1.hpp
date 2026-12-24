/**
 * @file Regfma1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REGFMA1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Regfma1`.
      enum class Regfma1InternalVariables : size_t
      {
        DELTA, ///< \f$\delta\f$ Internal voltage angle
        XE,    ///< \f$x_E\f$ Voltage-controller integrator
        PM,    ///< \f$P_M\f$ Filtered active power (component base)
        QM,    ///< \f$Q_M\f$ Filtered reactive power (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XPMAX, ///< \f$x_6\f$ Maximum active-power limiter integrator
        XPMIN, ///< \f$x_7\f$ Minimum active-power limiter integrator
        XQMAX, ///< \f$x_8\f$ Maximum reactive-power limiter integrator
        XQMIN, ///< \f$x_9\f$ Minimum reactive-power limiter integrator
        OMEGA, ///< \f$\omega\f$ Frequency deviation
        E,     ///< \f$E\f$ Internal voltage magnitude
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Regfma1`.
      enum class Regfma1ExternalVariables : size_t
      {
        PREF, ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        VR,
        VI,
      };

      enum class Regfma1CouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Droop-controlled grid-forming inverter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Regfma1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Regfma1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Regfma1, Regfma1Data>;

        static constexpr auto DELTA = static_cast<size_t>(Regfma1InternalVariables::DELTA);
        static constexpr auto XE    = static_cast<size_t>(Regfma1InternalVariables::XE);
        static constexpr auto PM    = static_cast<size_t>(Regfma1InternalVariables::PM);
        static constexpr auto QM    = static_cast<size_t>(Regfma1InternalVariables::QM);
        static constexpr auto VM    = static_cast<size_t>(Regfma1InternalVariables::VM);
        static constexpr auto XPMAX = static_cast<size_t>(Regfma1InternalVariables::XPMAX);
        static constexpr auto XPMIN = static_cast<size_t>(Regfma1InternalVariables::XPMIN);
        static constexpr auto XQMAX = static_cast<size_t>(Regfma1InternalVariables::XQMAX);
        static constexpr auto XQMIN = static_cast<size_t>(Regfma1InternalVariables::XQMIN);
        static constexpr auto OMEGA = static_cast<size_t>(Regfma1InternalVariables::OMEGA);
        static constexpr auto E     = static_cast<size_t>(Regfma1InternalVariables::E);
        static constexpr auto Y_IR  = static_cast<size_t>(Regfma1InternalVariables::IR);
        static constexpr auto Y_II  = static_cast<size_t>(Regfma1InternalVariables::II);
        static constexpr auto PBR   = static_cast<size_t>(Regfma1InternalVariables::PBR);
        static constexpr auto QBR   = static_cast<size_t>(Regfma1InternalVariables::QBR);

        static constexpr auto PREF = static_cast<size_t>(Regfma1ExternalVariables::PREF);
        static constexpr auto VREF = static_cast<size_t>(Regfma1ExternalVariables::VREF);
        static constexpr auto QREF = static_cast<size_t>(Regfma1ExternalVariables::QREF);
        static constexpr auto VR   = static_cast<size_t>(Regfma1ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Regfma1ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Regfma1CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Regfma1CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = REGFMA1_MANIFEST;

        explicit Regfma1(const ModelDataT& data);
        ~Regfma1() override;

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

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT TPf_{static_cast<RealT>(0.02)};
        RealT TQf_{static_cast<RealT>(0.02)};
        RealT TVf_{static_cast<RealT>(0.02)};
        RealT Re_{ZERO<RealT>};
        RealT Xe_{static_cast<RealT>(0.15)};
        RealT Imax_{static_cast<RealT>(2.0)};
        RealT Emax_{static_cast<RealT>(1.15)};
        RealT Emin_{ZERO<RealT>};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Qmax_{ONE<RealT>};
        RealT Qmin_{static_cast<RealT>(-1.0)};
        RealT Mp_{static_cast<RealT>(0.01)};
        RealT Mq_{static_cast<RealT>(0.05)};
        RealT Kpv_{ZERO<RealT>};
        RealT Kiv_{static_cast<RealT>(5.86)};
        RealT Kppmax_{static_cast<RealT>(0.01)};
        RealT Kipmax_{static_cast<RealT>(0.1)};
        RealT Kpqmax_{static_cast<RealT>(3.0)};
        RealT Kiqmax_{static_cast<RealT>(20.0)};
        bool  Vflag_{true};
        bool  QVflag_{true};

        /// Derived from the parameters and the initial operating point
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};
        RealT Kmin_{ZERO<RealT>};
        RealT SP_{ZERO<RealT>};
        RealT SQ_{ZERO<RealT>};
        RealT RP_{ZERO<RealT>};
        RealT RQ_{ZERO<RealT>};
        RealT limit_on_{ZERO<RealT>};
        RealT vpi_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
