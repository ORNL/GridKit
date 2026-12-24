/**
 * @file Reeca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REECA electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECA/ReecaData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Reeca`.
      enum class ReecaInternalVariables : size_t
      {
        VM,     ///< \f$V_\mathrm{meas}\f$ Filtered terminal voltage
        PM,     ///< \f$P_\mathrm{meas}\f$ Filtered electrical power (component base)
        XPIQ,   ///< \f$x_\mathrm{PIQ}\f$ Reactive-power control integrator
        XPIV,   ///< \f$x_\mathrm{PIV}\f$ Voltage control integrator (component base)
        QV,     ///< \f$Q_V\f$ Lagged reactive-current command (component base)
        PORD,   ///< \f$P_\mathrm{ord}\f$ Active-power order (component base)
        IQINJ,  ///< \f$I_\mathrm{qinj}\f$ Reactive-current injection (component base)
        IQV,    ///< \f$I_\mathrm{qv}\f$ Reactive-current injection candidate (component base)
        QSEL,   ///< \f$Q_\mathrm{ref}\f$ Selected reactive-power reference (component base)
        VPIQ,   ///< \f$V_\mathrm{PIQ}\f$ Reactive-power control output
        IQTAB,  ///< \f$I_\mathrm{q}^\mathrm{VDL}\f$ Voltage-dependent reactive-current limit (component base)
        IPTAB,  ///< \f$I_\mathrm{p}^\mathrm{VDL}\f$ Voltage-dependent active-current limit (component base)
        ICIRC,  ///< \f$I_\mathrm{circ}\f$ Current left on the current circle (component base)
        IQMAX,  ///< \f$I_\mathrm{q}^{\max}\f$ Reactive-current limit (component base)
        IPMAX,  ///< \f$I_\mathrm{p}^{\max}\f$ Active-current limit (component base)
        IQBASE, ///< \f$I_\mathrm{qbase}\f$ Voltage control output (component base)
        IQRAW,  ///< \f$I_\mathrm{q}^\mathrm{raw}\f$ Reactive current before the limit (component base)
        IQCMD,  ///< \f$I_\mathrm{q}^\mathrm{cmd}\f$ Reactive-current command (system base)
        IPCMD,  ///< \f$I_\mathrm{p}^\mathrm{cmd}\f$ Active-current command (system base)
      };

      /// External variables of a `Reeca`.
      enum class ReecaExternalVariables : size_t
      {
        OMEGA,  ///< \f$\omega\f$ Generator speed deviation
        PE,     ///< \f$P_\mathrm{e}\f$ Active power of the converter on system base
        QGEN,   ///< \f$Q_\mathrm{gen}\f$ Reactive power of the converter on system base
        QEXT,   ///< \f$Q_\mathrm{ext}\f$ Reactive-power reference
        PFAREF, ///< \f$\phi_\mathrm{pf}^\mathrm{ref}\f$ Power-factor angle reference
        PREF,   ///< \f$P_\mathrm{ref}\f$ Active-power reference on system base
        VR,
        VI,
      };

      enum class ReecaCouplingTerms : size_t
      {
      };

      /**
       * @brief Renewable energy electrical control model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Reeca : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename ReecaData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Reeca, ReecaData>;

        static constexpr auto VM     = static_cast<size_t>(ReecaInternalVariables::VM);
        static constexpr auto PM     = static_cast<size_t>(ReecaInternalVariables::PM);
        static constexpr auto XPIQ   = static_cast<size_t>(ReecaInternalVariables::XPIQ);
        static constexpr auto XPIV   = static_cast<size_t>(ReecaInternalVariables::XPIV);
        static constexpr auto QV     = static_cast<size_t>(ReecaInternalVariables::QV);
        static constexpr auto PORD   = static_cast<size_t>(ReecaInternalVariables::PORD);
        static constexpr auto IQINJ  = static_cast<size_t>(ReecaInternalVariables::IQINJ);
        static constexpr auto IQV    = static_cast<size_t>(ReecaInternalVariables::IQV);
        static constexpr auto QSEL   = static_cast<size_t>(ReecaInternalVariables::QSEL);
        static constexpr auto VPIQ   = static_cast<size_t>(ReecaInternalVariables::VPIQ);
        static constexpr auto IQTAB  = static_cast<size_t>(ReecaInternalVariables::IQTAB);
        static constexpr auto IPTAB  = static_cast<size_t>(ReecaInternalVariables::IPTAB);
        static constexpr auto ICIRC  = static_cast<size_t>(ReecaInternalVariables::ICIRC);
        static constexpr auto IQMAX  = static_cast<size_t>(ReecaInternalVariables::IQMAX);
        static constexpr auto IPMAX  = static_cast<size_t>(ReecaInternalVariables::IPMAX);
        static constexpr auto IQBASE = static_cast<size_t>(ReecaInternalVariables::IQBASE);
        static constexpr auto IQRAW  = static_cast<size_t>(ReecaInternalVariables::IQRAW);
        static constexpr auto IQCMD  = static_cast<size_t>(ReecaInternalVariables::IQCMD);
        static constexpr auto IPCMD  = static_cast<size_t>(ReecaInternalVariables::IPCMD);

        static constexpr auto OMEGA  = static_cast<size_t>(ReecaExternalVariables::OMEGA);
        static constexpr auto PE     = static_cast<size_t>(ReecaExternalVariables::PE);
        static constexpr auto QGEN   = static_cast<size_t>(ReecaExternalVariables::QGEN);
        static constexpr auto QEXT   = static_cast<size_t>(ReecaExternalVariables::QEXT);
        static constexpr auto PFAREF = static_cast<size_t>(ReecaExternalVariables::PFAREF);
        static constexpr auto PREF   = static_cast<size_t>(ReecaExternalVariables::PREF);
        static constexpr auto VR     = static_cast<size_t>(ReecaExternalVariables::VR);
        static constexpr auto VI     = static_cast<size_t>(ReecaExternalVariables::VI);

      public:
        static constexpr const auto& manifest = REECA_MANIFEST;

        explicit Reeca(const ModelDataT& data);
        ~Reeca() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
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

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT iqcmd_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pe_{ZERO<RealT>};
        RealT qgen_{ZERO<RealT>};
        RealT qext_{ZERO<RealT>};
        RealT pfaref_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        bool  PfFlag_{false};
        bool  VFlag_{false};
        bool  QFlag_{false};
        bool  Pqflag_{false};
        bool  Pflag_{false};
        RealT Vdip_{static_cast<RealT>(0.85)};
        RealT Vup_{static_cast<RealT>(1.15)};
        RealT Trv_{static_cast<RealT>(0.02)};
        RealT dbd1_{static_cast<RealT>(-0.05)};
        RealT dbd2_{static_cast<RealT>(0.05)};
        RealT kqv_{static_cast<RealT>(2.0)};
        RealT Iqh1_{static_cast<RealT>(1.05)};
        RealT Iql1_{static_cast<RealT>(-1.05)};
        RealT Vref0_{ZERO<RealT>};
        RealT Iqfrz_{ZERO<RealT>};
        RealT Thld_{ZERO<RealT>};
        RealT Thld2_{ZERO<RealT>};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Qmax_{static_cast<RealT>(0.436)};
        RealT Qmin_{static_cast<RealT>(-0.436)};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Kqp_{ZERO<RealT>};
        RealT Kqi_{static_cast<RealT>(0.1)};
        RealT Kvp_{ONE<RealT>};
        RealT Kvi_{static_cast<RealT>(40.0)};
        RealT Vref1_{ZERO<RealT>};
        RealT Tiq_{static_cast<RealT>(0.02)};
        RealT dPmax_{static_cast<RealT>(99.0)};
        RealT dPmin_{static_cast<RealT>(-99.0)};
        RealT Pmax_{static_cast<RealT>(1.12)};
        RealT Pmin_{ZERO<RealT>};
        RealT Tpord_{static_cast<RealT>(0.02)};
        RealT Imax_{static_cast<RealT>(1.3)};
        RealT vq1_{ZERO<RealT>};
        RealT lq1_{static_cast<RealT>(0.75)};
        RealT vq2_{static_cast<RealT>(0.2)};
        RealT lq2_{static_cast<RealT>(0.75)};
        RealT vq3_{static_cast<RealT>(0.5)};
        RealT lq3_{static_cast<RealT>(0.75)};
        RealT vq4_{ONE<RealT>};
        RealT lq4_{static_cast<RealT>(0.75)};
        RealT vp1_{static_cast<RealT>(0.2)};
        RealT lp1_{static_cast<RealT>(1.11)};
        RealT vp2_{static_cast<RealT>(0.5)};
        RealT lp2_{static_cast<RealT>(1.11)};
        RealT vp3_{static_cast<RealT>(0.75)};
        RealT lp3_{static_cast<RealT>(1.11)};
        RealT vp4_{ONE<RealT>};
        RealT lp4_{static_cast<RealT>(1.11)};
        RealT MVABase_{static_cast<RealT>(100.0)};

        /// Derived from the parameters and the initial operating point
        RealT pf_on_{ZERO<RealT>};
        RealT q_on_{ZERO<RealT>};
        RealT pi_on_{ZERO<RealT>};
        RealT direct_on_{ZERO<RealT>};
        RealT pq_on_{ZERO<RealT>};
        RealT speed_on_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};
        RealT Vref_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
