/**
 * @file Reece.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REECE electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/ReeceData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Reece`.
      enum class ReeceInternalVariables : size_t
      {
        VM,     ///< \f$V_\mathrm{meas}\f$ Filtered terminal voltage
        PM,     ///< \f$P_\mathrm{meas}\f$ Filtered electrical power (component base)
        XPIQ,   ///< \f$x_\mathrm{PIQ}\f$ Reactive-power control integrator (component base)
        XPIV,   ///< \f$x_\mathrm{PIV}\f$ Voltage control integrator (component base)
        QV,     ///< \f$Q_V\f$ Lagged reactive-current command (component base)
        PORD,   ///< \f$P_\mathrm{ord}\f$ Active-power order (component base)
        VCOMP,  ///< \f$V_\mathrm{comp}\f$ Filtered compensated voltage
        XPIP,   ///< \f$x_\mathrm{PIP}\f$ Active-power control integrator (component base)
        PRL,    ///< \f$P_\mathrm{rl}\f$ Rate-limited active-power reference (component base)
        IQINJ,  ///< \f$I_\mathrm{qinj}\f$ Reactive-current injection (component base)
        QSEL,   ///< \f$Q_\mathrm{ref}\f$ Selected reactive-power reference (component base)
        VPIQ,   ///< \f$V_\mathrm{PIQ}\f$ Reactive-power control output (component base)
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

      /// External variables of a `Reece`.
      enum class ReeceExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        PE,    ///< \f$P_\mathrm{e}\f$ Active power of the converter on system base
        QGEN,  ///< \f$Q_\mathrm{gen}\f$ Reactive power of the converter on system base
        IR,    ///< \f$I_r\f$ Terminal current of the converter, real component on system base
        II,    ///< \f$I_i\f$ Terminal current of the converter, imaginary component on system base
        PAUX,  ///< \f$P_\mathrm{aux}\f$ Auxiliary active-power signal on system base
        QEXT,  ///< \f$Q_\mathrm{ext}\f$ Reactive-power reference
        PREF,  ///< \f$P_\mathrm{ref}\f$ Active-power reference on system base
        VR,
        VI,
      };

      enum class ReeceCouplingTerms : size_t
      {
      };

      /**
       * @brief Renewable energy electrical control model with a local active-power control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Reece : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename ReeceData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Reece, ReeceData>;

        static constexpr auto VM     = static_cast<size_t>(ReeceInternalVariables::VM);
        static constexpr auto PM     = static_cast<size_t>(ReeceInternalVariables::PM);
        static constexpr auto XPIQ   = static_cast<size_t>(ReeceInternalVariables::XPIQ);
        static constexpr auto XPIV   = static_cast<size_t>(ReeceInternalVariables::XPIV);
        static constexpr auto QV     = static_cast<size_t>(ReeceInternalVariables::QV);
        static constexpr auto PORD   = static_cast<size_t>(ReeceInternalVariables::PORD);
        static constexpr auto VCOMP  = static_cast<size_t>(ReeceInternalVariables::VCOMP);
        static constexpr auto XPIP   = static_cast<size_t>(ReeceInternalVariables::XPIP);
        static constexpr auto PRL    = static_cast<size_t>(ReeceInternalVariables::PRL);
        static constexpr auto IQINJ  = static_cast<size_t>(ReeceInternalVariables::IQINJ);
        static constexpr auto QSEL   = static_cast<size_t>(ReeceInternalVariables::QSEL);
        static constexpr auto VPIQ   = static_cast<size_t>(ReeceInternalVariables::VPIQ);
        static constexpr auto IQTAB  = static_cast<size_t>(ReeceInternalVariables::IQTAB);
        static constexpr auto IPTAB  = static_cast<size_t>(ReeceInternalVariables::IPTAB);
        static constexpr auto ICIRC  = static_cast<size_t>(ReeceInternalVariables::ICIRC);
        static constexpr auto IQMAX  = static_cast<size_t>(ReeceInternalVariables::IQMAX);
        static constexpr auto IPMAX  = static_cast<size_t>(ReeceInternalVariables::IPMAX);
        static constexpr auto IQBASE = static_cast<size_t>(ReeceInternalVariables::IQBASE);
        static constexpr auto IQRAW  = static_cast<size_t>(ReeceInternalVariables::IQRAW);
        static constexpr auto IQCMD  = static_cast<size_t>(ReeceInternalVariables::IQCMD);
        static constexpr auto IPCMD  = static_cast<size_t>(ReeceInternalVariables::IPCMD);

        static constexpr auto OMEGA = static_cast<size_t>(ReeceExternalVariables::OMEGA);
        static constexpr auto PE    = static_cast<size_t>(ReeceExternalVariables::PE);
        static constexpr auto QGEN  = static_cast<size_t>(ReeceExternalVariables::QGEN);
        static constexpr auto IR    = static_cast<size_t>(ReeceExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(ReeceExternalVariables::II);
        static constexpr auto PAUX  = static_cast<size_t>(ReeceExternalVariables::PAUX);
        static constexpr auto QEXT  = static_cast<size_t>(ReeceExternalVariables::QEXT);
        static constexpr auto PREF  = static_cast<size_t>(ReeceExternalVariables::PREF);
        static constexpr auto VR    = static_cast<size_t>(ReeceExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(ReeceExternalVariables::VI);

      public:
        static constexpr const auto& manifest = REECE_MANIFEST;

        explicit Reece(const ModelDataT& data);
        ~Reece() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT qext_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        bool  Vcmpflag_{false};
        bool  PfFlag_{false};
        bool  VFlag_{false};
        IdxT  QFlag_{0};
        bool  PEflag_{false};
        bool  Pflag_{false};
        bool  Pqflag_{false};
        bool  PqflagFRT_{false};
        RealT MVABase_{static_cast<RealT>(100.0)};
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
        RealT QVmax_{static_cast<RealT>(0.436)};
        RealT QVmin_{static_cast<RealT>(-0.436)};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Kqp_{ZERO<RealT>};
        RealT Kqi_{static_cast<RealT>(0.1)};
        RealT Kpp_{ZERO<RealT>};
        RealT Kpi_{ONE<RealT>};
        RealT Kvp_{ONE<RealT>};
        RealT Kvi_{static_cast<RealT>(40.0)};
        RealT Vref1_{ZERO<RealT>};
        RealT Tiq_{static_cast<RealT>(0.02)};
        RealT dPmax_{static_cast<RealT>(99.0)};
        RealT dPmin_{static_cast<RealT>(-99.0)};
        RealT Pmax_{static_cast<RealT>(1.12)};
        RealT Pmin_{ZERO<RealT>};
        RealT Imax_{static_cast<RealT>(1.3)};
        RealT Tpord_{static_cast<RealT>(0.02)};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Tr1_{static_cast<RealT>(0.02)};
        RealT Kc_{ZERO<RealT>};
        RealT Ke_{ZERO<RealT>};
        RealT Vblkh_{static_cast<RealT>(2.0)};
        RealT Vblkl_{ZERO<RealT>};
        RealT Tblkdelay_{ZERO<RealT>};
        RealT Vq1_{ZERO<RealT>};
        RealT Iq1_{static_cast<RealT>(0.75)};
        RealT Vq2_{static_cast<RealT>(0.2)};
        RealT Iq2_{static_cast<RealT>(0.75)};
        RealT Vq3_{static_cast<RealT>(0.5)};
        RealT Iq3_{static_cast<RealT>(0.75)};
        RealT Vq4_{ONE<RealT>};
        RealT Iq4_{static_cast<RealT>(0.75)};
        RealT Vq5_{ZERO<RealT>};
        RealT Iq5_{ZERO<RealT>};
        RealT Vq6_{ZERO<RealT>};
        RealT Iq6_{ZERO<RealT>};
        RealT Vq7_{ZERO<RealT>};
        RealT Iq7_{ZERO<RealT>};
        RealT Vq8_{ZERO<RealT>};
        RealT Iq8_{ZERO<RealT>};
        RealT Vq9_{ZERO<RealT>};
        RealT Iq9_{ZERO<RealT>};
        RealT Vq10_{ZERO<RealT>};
        RealT Iq10_{ZERO<RealT>};
        RealT Vp1_{static_cast<RealT>(0.2)};
        RealT Ip1_{static_cast<RealT>(1.11)};
        RealT Vp2_{static_cast<RealT>(0.5)};
        RealT Ip2_{static_cast<RealT>(1.11)};
        RealT Vp3_{static_cast<RealT>(0.75)};
        RealT Ip3_{static_cast<RealT>(1.11)};
        RealT Vp4_{ONE<RealT>};
        RealT Ip4_{static_cast<RealT>(1.11)};
        RealT Vp5_{ZERO<RealT>};
        RealT Ip5_{ZERO<RealT>};
        RealT Vp6_{ZERO<RealT>};
        RealT Ip6_{ZERO<RealT>};
        RealT Vp7_{ZERO<RealT>};
        RealT Ip7_{ZERO<RealT>};
        RealT Vp8_{ZERO<RealT>};
        RealT Ip8_{ZERO<RealT>};
        RealT Vp9_{ZERO<RealT>};
        RealT Ip9_{ZERO<RealT>};
        RealT Vp10_{ZERO<RealT>};
        RealT Ip10_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT vcmp_on_{ZERO<RealT>};
        RealT q_on_{ZERO<RealT>};
        RealT q2_on_{ZERO<RealT>};
        RealT lag_on_{ZERO<RealT>};
        RealT pi_on_{ZERO<RealT>};
        RealT direct_on_{ZERO<RealT>};
        RealT pe_on_{ZERO<RealT>};
        RealT frt_on_{ZERO<RealT>};
        RealT pf_on_{ZERO<RealT>};
        RealT pq_on_{ZERO<RealT>};
        RealT speed_on_{ZERO<RealT>};
        RealT Vlow_{ZERO<RealT>};
        RealT Ieps_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};
        RealT Vref_{ZERO<RealT>};
        RealT Trl_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
