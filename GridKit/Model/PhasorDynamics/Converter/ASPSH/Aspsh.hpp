/**
 * @file Aspsh.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ASPSH converter model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/ASPSH/AspshData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Aspsh`.
      enum class AspshInternalVariables : size_t
      {
        XBF,   ///< \f$x_\mathrm{bf}\f$ Filtered bus frequency
        XN,    ///< \f$x_\mathrm{n}\f$ Shaping lead-lag state
        XFF,   ///< \f$x_\mathrm{ff}\f$ Filtered frequency error
        XI,    ///< \f$x_I\f$ Frequency governor integrator (component base)
        PD,    ///< \f$P_D\f$ Fast frequency response to the deviation (component base)
        PSET,  ///< \f$P_\mathrm{set}\f$ Power setpoint (component base)
        XGF,   ///< \f$x_\mathrm{gf}\f$ Filtered gate reference
        XGI,   ///< \f$x_\mathrm{gi}\f$ Turbine governor integrator
        XGD,   ///< \f$x_\mathrm{gd}\f$ Turbine governor derivative state
        V,     ///< \f$v\f$ Gate velocity
        G,     ///< \f$g\f$ Gate position
        Q,     ///< \f$q\f$ Pump-turbine flow
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VF,    ///< \f$V_f\f$ Filtered regulated voltage
        XV,    ///< \f$x_V\f$ Voltage regulator integrator
        EQCMD, ///< \f$E_q^\mathrm{cmd}\f$ Internal voltage command
        PF,    ///< \f$P_f\f$ Filtered electrical power (component base)
        XP,    ///< \f$x_P\f$ Active-power regulator integrator (component base)
        PORD,  ///< \f$P_\mathrm{ord}\f$ Active-power order (component base)
        EQ,    ///< \f$E_q\f$ Internal voltage
        IP,    ///< \f$I_p\f$ Active-current state (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        HEAD,  ///< \f$H_\mathrm{t}\f$ Pump-turbine head
        EHV,   ///< \f$e_\mathrm{HV}\f$ High-voltage logic before its limits (component base)
      };

      /// External variables of a `Aspsh`.
      enum class AspshExternalVariables : size_t
      {
        FREQ,    ///< \f$f\f$ Bus frequency, absolute per unit
        FREQREF, ///< \f$f^\mathrm{ref}\f$ Frequency reference, absolute per unit
        PREF,    ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        VREF,    ///< \f$V^\mathrm{ref}\f$ Voltage-control reference
        VREG,    ///< \f$V_\mathrm{reg}\f$ Regulated voltage magnitude
        HEAD2,   ///< \f$H_{\mathrm{t}2}\f$ Head of unit 2 on the shared penstock
        HEAD3,   ///< \f$H_{\mathrm{t}3}\f$ Head of unit 3 on the shared penstock
        HEAD4,   ///< \f$H_{\mathrm{t}4}\f$ Head of unit 4 on the shared penstock
        VR,      ///< \f$V_r\f$ Terminal voltage, real component
        VI,      ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      /// Coupling terms of a `Aspsh`.
      enum class AspshCouplingTerms : size_t
      {
        IR,      ///< \f$I_r\f$ Current into the bus, real component (system base)
        II,      ///< \f$I_i\f$ Current into the bus, imaginary component (system base)
        PBRANCH, ///< \f$P^\mathrm{br}\f$ Active power into the bus
        QBRANCH, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus
      };

      /**
       * @brief ASPSH is an adjustable-speed pumped storage hydro unit with a doubly fed induction machine (type 3): a pump-turbine with gate and speed control, a frequency governor, the converter control, and the generator and converter.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Aspsh : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::in_service_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename AspshData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Aspsh, AspshData>;

        static constexpr auto XBF   = static_cast<size_t>(AspshInternalVariables::XBF);
        static constexpr auto XN    = static_cast<size_t>(AspshInternalVariables::XN);
        static constexpr auto XFF   = static_cast<size_t>(AspshInternalVariables::XFF);
        static constexpr auto XI    = static_cast<size_t>(AspshInternalVariables::XI);
        static constexpr auto PD    = static_cast<size_t>(AspshInternalVariables::PD);
        static constexpr auto PSET  = static_cast<size_t>(AspshInternalVariables::PSET);
        static constexpr auto XGF   = static_cast<size_t>(AspshInternalVariables::XGF);
        static constexpr auto XGI   = static_cast<size_t>(AspshInternalVariables::XGI);
        static constexpr auto XGD   = static_cast<size_t>(AspshInternalVariables::XGD);
        static constexpr auto V     = static_cast<size_t>(AspshInternalVariables::V);
        static constexpr auto G     = static_cast<size_t>(AspshInternalVariables::G);
        static constexpr auto Q     = static_cast<size_t>(AspshInternalVariables::Q);
        static constexpr auto OMEGA = static_cast<size_t>(AspshInternalVariables::OMEGA);
        static constexpr auto VF    = static_cast<size_t>(AspshInternalVariables::VF);
        static constexpr auto XV    = static_cast<size_t>(AspshInternalVariables::XV);
        static constexpr auto EQCMD = static_cast<size_t>(AspshInternalVariables::EQCMD);
        static constexpr auto PF    = static_cast<size_t>(AspshInternalVariables::PF);
        static constexpr auto XP    = static_cast<size_t>(AspshInternalVariables::XP);
        static constexpr auto PORD  = static_cast<size_t>(AspshInternalVariables::PORD);
        static constexpr auto EQ    = static_cast<size_t>(AspshInternalVariables::EQ);
        static constexpr auto IP    = static_cast<size_t>(AspshInternalVariables::IP);
        static constexpr auto VM    = static_cast<size_t>(AspshInternalVariables::VM);
        static constexpr auto HEAD  = static_cast<size_t>(AspshInternalVariables::HEAD);
        static constexpr auto EHV   = static_cast<size_t>(AspshInternalVariables::EHV);

        static constexpr auto FREQ    = static_cast<size_t>(AspshExternalVariables::FREQ);
        static constexpr auto FREQREF = static_cast<size_t>(AspshExternalVariables::FREQREF);
        static constexpr auto PREF    = static_cast<size_t>(AspshExternalVariables::PREF);
        static constexpr auto VREF    = static_cast<size_t>(AspshExternalVariables::VREF);
        static constexpr auto VREG    = static_cast<size_t>(AspshExternalVariables::VREG);
        static constexpr auto HEAD2   = static_cast<size_t>(AspshExternalVariables::HEAD2);
        static constexpr auto HEAD3   = static_cast<size_t>(AspshExternalVariables::HEAD3);
        static constexpr auto HEAD4   = static_cast<size_t>(AspshExternalVariables::HEAD4);
        static constexpr auto VR      = static_cast<size_t>(AspshExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(AspshExternalVariables::VI);

        static constexpr auto IR      = static_cast<size_t>(AspshCouplingTerms::IR);
        static constexpr auto II      = static_cast<size_t>(AspshCouplingTerms::II);
        static constexpr auto PBRANCH = static_cast<size_t>(AspshCouplingTerms::PBRANCH);
        static constexpr auto QBRANCH = static_cast<size_t>(AspshCouplingTerms::QBRANCH);

        static constexpr size_t UNITS = 4;
        using PenstockT               = std::array<std::array<RealT, UNITS>, UNITS>;

        static constexpr RealT KW   = static_cast<RealT>(1.25);
        static constexpr RealT KL   = static_cast<RealT>(100.0);
        static constexpr RealT KHV  = static_cast<RealT>(10.0);
        static constexpr RealT VA0  = static_cast<RealT>(0.4);
        static constexpr RealT VA1  = static_cast<RealT>(0.8);
        static constexpr RealT VDIV = static_cast<RealT>(0.01);

        /// Pump maps of Appendix A
        static constexpr std::array<RealT, 3> PGATE{0.4, 0.96, 1.0};
        static constexpr std::array<RealT, 3> GATE{0.4, 0.96, 0.99};
        static constexpr std::array<RealT, 8> PEFF{0.5, 0.7, 0.8, 0.84, 0.88, 0.9, 0.92, 1.0};
        static constexpr std::array<RealT, 8> EFF{0.4, 0.6, 0.85, 0.87, 0.88, 0.89, 0.91, 0.85};

      public:
        static constexpr const auto& manifest = ASPSH_MANIFEST;

        explicit Aspsh(const ModelDataT& data);
        ~Aspsh() override;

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

        PenstockT                                     penstock() const;
        RealT                                         cofactor(const PenstockT& t, size_t j) const;
        __attribute__((always_inline)) inline ScalarT terminalVoltage(ScalarT vr, ScalarT vi) const;
        __attribute__((always_inline)) inline ScalarT deadband(ScalarT error) const;
        __attribute__((always_inline)) inline ScalarT pullBack(ScalarT omega) const;
        __attribute__((always_inline)) inline ScalarT gateReference(ScalarT pset) const;
        __attribute__((always_inline)) inline ScalarT speedError(ScalarT pset, ScalarT omega, ScalarT g) const;
        __attribute__((always_inline)) inline ScalarT powerGain(ScalarT pset) const;
        __attribute__((always_inline)) inline ScalarT mechanicalPower(ScalarT pset, ScalarT head, ScalarT q, ScalarT g, ScalarT omega) const;
        __attribute__((always_inline)) inline ScalarT activeCommand(ScalarT pord, ScalarT ec) const;
        __attribute__((always_inline)) inline ScalarT activeCurrent(ScalarT ip, ScalarT ec) const;
        __attribute__((always_inline)) inline ScalarT highVoltageCurrent(ScalarT ehv) const;

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT head_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT freqref_{ONE<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vreg_{ZERO<RealT>};
        RealT head2_{ONE<RealT>};
        RealT head3_{ONE<RealT>};
        RealT head4_{ONE<RealT>};
        RealT gate_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  IMODE_{1};
        RealT Tbf_{static_cast<RealT>(0.02)};
        RealT DB_{ZERO<RealT>};
        RealT Tn_{ONE<RealT>};
        RealT Tnp_{ONE<RealT>};
        RealT Tff_{static_cast<RealT>(0.02)};
        RealT rr_{ONE<RealT>};
        RealT Tr_{ONE<RealT>};
        RealT R_{static_cast<RealT>(0.03)};
        RealT Hv_{ZERO<RealT>};
        RealT Dv_{ZERO<RealT>};
        RealT TD_{static_cast<RealT>(0.02)};
        RealT dPsetmin_{static_cast<RealT>(-10.0)};
        RealT dPsetmax_{static_cast<RealT>(10.0)};
        RealT H_{static_cast<RealT>(4.0)};
        RealT wPBmin_{static_cast<RealT>(-0.5)};
        RealT wPBmax_{static_cast<RealT>(0.5)};
        RealT Klim_{static_cast<RealT>(40.0)};
        RealT Kg1_{ONE<RealT>};
        RealT Tg1_{static_cast<RealT>(0.5)};
        RealT Kp1_{static_cast<RealT>(10.0)};
        RealT Tp1_{static_cast<RealT>(0.1)};
        RealT Kpgov_{static_cast<RealT>(3.0)};
        RealT Kigov_{static_cast<RealT>(0.2)};
        RealT Kdgov_{ZERO<RealT>};
        RealT Tdgov_{static_cast<RealT>(0.1)};
        RealT Gmin1_{ZERO<RealT>};
        RealT Gmax1_{ONE<RealT>};
        RealT Gmin2_{ZERO<RealT>};
        RealT Gmax2_{static_cast<RealT>(1.02)};
        RealT rgate_{ZERO<RealT>};
        RealT Dturb_{static_cast<RealT>(0.5)};
        RealT At_{static_cast<RealT>(1.2)};
        RealT Trate_{ONE<RealT>};
        RealT H0_{ONE<RealT>};
        RealT Kpsp_{ZERO<RealT>};
        RealT Kisp_{ZERO<RealT>};
        RealT qnl_{static_cast<RealT>(0.08)};
        RealT VOP1_{static_cast<RealT>(0.2)};
        RealT VCL1_{static_cast<RealT>(-0.2)};
        RealT Tw_{static_cast<RealT>(1.72)};
        RealT A0_{static_cast<RealT>(1.174)};
        RealT B0_{static_cast<RealT>(-0.0666)};
        RealT C0_{static_cast<RealT>(-0.354)};
        RealT Tw11_{static_cast<RealT>(0.84)};
        RealT Tw12_{static_cast<RealT>(0.52)};
        RealT Tw13_{static_cast<RealT>(0.52)};
        RealT Tw14_{static_cast<RealT>(0.52)};
        RealT Tw21_{static_cast<RealT>(0.52)};
        RealT Tw22_{static_cast<RealT>(0.84)};
        RealT Tw23_{static_cast<RealT>(0.52)};
        RealT Tw24_{static_cast<RealT>(0.52)};
        RealT Tw31_{static_cast<RealT>(0.52)};
        RealT Tw32_{static_cast<RealT>(0.52)};
        RealT Tw33_{static_cast<RealT>(0.84)};
        RealT Tw34_{static_cast<RealT>(0.52)};
        RealT Tw41_{static_cast<RealT>(0.52)};
        RealT Tw42_{static_cast<RealT>(0.52)};
        RealT Tw43_{static_cast<RealT>(0.52)};
        RealT Tw44_{static_cast<RealT>(0.84)};
        RealT Tv_{static_cast<RealT>(0.2)};
        RealT Kpv_{ONE<RealT>};
        RealT Kiv_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.2)};
        RealT Eqmin_{static_cast<RealT>(0.9)};
        RealT Eqmax_{static_cast<RealT>(1.1)};
        RealT Tp_{static_cast<RealT>(0.02)};
        RealT Kptrq_{ONE<RealT>};
        RealT Kitrq_{ONE<RealT>};
        RealT Tpo_{static_cast<RealT>(0.02)};
        RealT Pmin_{static_cast<RealT>(-1.0)};
        RealT Pmax_{ONE<RealT>};
        RealT dPmin_{static_cast<RealT>(-10.0)};
        RealT dPmax_{static_cast<RealT>(10.0)};
        RealT IPmin_{static_cast<RealT>(-1.2)};
        RealT IPmax_{static_cast<RealT>(1.2)};
        RealT Tiqcmd_{static_cast<RealT>(0.2)};
        RealT Tipcmd_{static_cast<RealT>(0.2)};
        RealT VLVPL1_{static_cast<RealT>(0.5)};
        RealT VLVPL2_{static_cast<RealT>(0.9)};
        RealT GLVPL_{ONE<RealT>};
        RealT VHVRCR_{static_cast<RealT>(1.1)};
        RealT CurHVRCR_{static_cast<RealT>(2.0)};
        RealT RIP_LVPL_{static_cast<RealT>(15.0)};
        RealT T_LVPL_{static_cast<RealT>(0.02)};
        RealT Xeq_{static_cast<RealT>(0.8)};

        /// Derived from the parameters and the initial operating point
        RealT                    wopt_{ZERO<RealT>};
        RealT                    gopt_{ZERO<RealT>};
        RealT                    mode_on_{ZERO<RealT>};
        RealT                    mode_sign_{ZERO<RealT>};
        RealT                    vreg_on_{ZERO<RealT>};
        RealT                    lvpl_on_{ZERO<RealT>};
        RealT                    pgate_{ZERO<RealT>};
        std::array<RealT, UNITS> head_gain_{};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
