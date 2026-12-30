/**
 * @file Vhvdc3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the VHVDC3 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC3/Vhvdc3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Vhvdc3`.
      enum class Vhvdc3InternalVariables : size_t
      {
        U1,    ///< \f$u_1\f$ DC voltage of converter 1
        U2,    ///< \f$u_2\f$ DC voltage of converter 2
        IL,    ///< \f$i_L\f$ Current of the DC line
        SCH,   ///< \f$s_\mathrm{ch}\f$ Chopper state
        ECH,   ///< \f$E_\mathrm{CH}\f$ Chopper energy
        S,     ///< \f$s\f$ Trip command
        VM1,   ///< \f$V_{M1}\f$ Filtered voltage of bus 1
        VM2,   ///< \f$V_{M2}\f$ Filtered voltage of bus 2
        PM1,   ///< \f$P_{M1}\f$ Filtered active power into bus 1 (component base)
        PM2,   ///< \f$P_{M2}\f$ Filtered active power into bus 2 (component base)
        QM1,   ///< \f$Q_{M1}\f$ Filtered reactive power into bus 1 (component base)
        QM2,   ///< \f$Q_{M2}\f$ Filtered reactive power into bus 2 (component base)
        XV1,   ///< \f$x_{V1}\f$ Voltage control integrator, bus 1 (component base)
        XV2,   ///< \f$x_{V2}\f$ Voltage control integrator, bus 2 (component base)
        XQ1,   ///< \f$x_{Q1}\f$ Reactive power control integrator of bus 1, or grid-forming reactive current integrator with $s_G = 1$ (component base)
        XQ2,   ///< \f$x_{Q2}\f$ Reactive power control integrator of bus 2 (component base)
        QR1,   ///< \f$Q_{R1}\f$ Ramp-limited reactive command, bus 1 (component base)
        QR2,   ///< \f$Q_{R2}\f$ Ramp-limited reactive command, bus 2 (component base)
        PF,    ///< \f$P_F\f$ Filtered active power of converter 1 (component base)
        WM,    ///< \f$\omega_M\f$ Filtered frequency deviation of bus 1
        PR,    ///< \f$P_R\f$ Ramp-limited power reference (component base)
        XD,    ///< \f$x_d\f$ Active power control integrator, or grid-forming active current integrator with $s_G = 1$ (component base)
        XU,    ///< \f$x_U\f$ DC voltage control integrator (component base)
        XW,    ///< \f$x_\omega\f$ Secondary frequency control integrator (component base)
        OMEGA, ///< \f$\omega\f$ Frequency deviation of the droop control
        XL,    ///< \f$x_L\f$ Active power limiter integrator
        DELTA, ///< \f$\delta\f$ Angle of the grid-forming frame
        IG,    ///< \f$I_G\f$ Grid-forming reactive current (component base)
        ID1,   ///< \f$I_{d1}\f$ Active current of converter 1 (component base)
        ID2,   ///< \f$I_{d2}\f$ Active current of converter 2 (component base)
        ED1,   ///< \f$E_{d1}\f$ Source voltage of converter 1, direct component
        ED2,   ///< \f$E_{d2}\f$ Source voltage of converter 2, direct component
        EQ1,   ///< \f$E_{q1}\f$ Source voltage of converter 1, quadrature component
        EQ2,   ///< \f$E_{q2}\f$ Source voltage of converter 2, quadrature component
        SB1,   ///< \f$s_{B1}\f$ Blocking of converter 1
        SB2,   ///< \f$s_{B2}\f$ Blocking of converter 2
      };

      /// External variables of a `Vhvdc3`.
      enum class Vhvdc3ExternalVariables : size_t
      {
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active power reference of converter 1 on system base
        UDCREF, ///< \f$U_\mathrm{dc}^\mathrm{ref}\f$ DC voltage reference of converter 2
        VQREF1, ///< \f$X_1^\mathrm{ref}\f$ Reactive control reference of bus 1
        VQREF2, ///< \f$X_2^\mathrm{ref}\f$ Reactive control reference of bus 2
        QREF1,  ///< \f$Q_1^\mathrm{ref}\f$ Grid-forming reactive power reference on system base
        VAUX1,  ///< \f$V_1^\mathrm{aux}\f$ Auxiliary voltage signal of bus 1
        VAUX2,  ///< \f$V_2^\mathrm{aux}\f$ Auxiliary voltage signal of bus 2
        FREQ1,  ///< \f$f_1\f$ Frequency of bus 1, absolute per unit
        VR1,    ///< \f$V_{r1}\f$ Voltage of bus 1, real component
        VI1,    ///< \f$V_{i1}\f$ Voltage of bus 1, imaginary component
        VR2,    ///< \f$V_{r2}\f$ Voltage of bus 2, real component
        VI2,    ///< \f$V_{i2}\f$ Voltage of bus 2, imaginary component
      };

      /// Coupling terms of a `Vhvdc3`.
      enum class Vhvdc3CouplingTerms : size_t
      {
        IR1, ///< \f$I_{r1}\f$ Current into the bus, real component, bus 1 (system base)
        II1, ///< \f$I_{i1}\f$ Current into the bus, imaginary component, bus 1 (system base)
        IR2, ///< \f$I_{r2}\f$ Current into the bus, real component, bus 2 (system base)
        II2, ///< \f$I_{i2}\f$ Current into the bus, imaginary component, bus 2 (system base)
      };

      /**
       * @brief Generic VSC DC line with a voltage source interface and grid-forming control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Vhvdc3 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::in_service_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Vhvdc3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Vhvdc3, Vhvdc3Data>;

        static constexpr auto U1    = static_cast<size_t>(Vhvdc3InternalVariables::U1);
        static constexpr auto U2    = static_cast<size_t>(Vhvdc3InternalVariables::U2);
        static constexpr auto IL    = static_cast<size_t>(Vhvdc3InternalVariables::IL);
        static constexpr auto SCH   = static_cast<size_t>(Vhvdc3InternalVariables::SCH);
        static constexpr auto ECH   = static_cast<size_t>(Vhvdc3InternalVariables::ECH);
        static constexpr auto S     = static_cast<size_t>(Vhvdc3InternalVariables::S);
        static constexpr auto VM1   = static_cast<size_t>(Vhvdc3InternalVariables::VM1);
        static constexpr auto VM2   = static_cast<size_t>(Vhvdc3InternalVariables::VM2);
        static constexpr auto PM1   = static_cast<size_t>(Vhvdc3InternalVariables::PM1);
        static constexpr auto PM2   = static_cast<size_t>(Vhvdc3InternalVariables::PM2);
        static constexpr auto QM1   = static_cast<size_t>(Vhvdc3InternalVariables::QM1);
        static constexpr auto QM2   = static_cast<size_t>(Vhvdc3InternalVariables::QM2);
        static constexpr auto XV1   = static_cast<size_t>(Vhvdc3InternalVariables::XV1);
        static constexpr auto XV2   = static_cast<size_t>(Vhvdc3InternalVariables::XV2);
        static constexpr auto XQ1   = static_cast<size_t>(Vhvdc3InternalVariables::XQ1);
        static constexpr auto XQ2   = static_cast<size_t>(Vhvdc3InternalVariables::XQ2);
        static constexpr auto QR1   = static_cast<size_t>(Vhvdc3InternalVariables::QR1);
        static constexpr auto QR2   = static_cast<size_t>(Vhvdc3InternalVariables::QR2);
        static constexpr auto PF    = static_cast<size_t>(Vhvdc3InternalVariables::PF);
        static constexpr auto WM    = static_cast<size_t>(Vhvdc3InternalVariables::WM);
        static constexpr auto PR    = static_cast<size_t>(Vhvdc3InternalVariables::PR);
        static constexpr auto XD    = static_cast<size_t>(Vhvdc3InternalVariables::XD);
        static constexpr auto XU    = static_cast<size_t>(Vhvdc3InternalVariables::XU);
        static constexpr auto XW    = static_cast<size_t>(Vhvdc3InternalVariables::XW);
        static constexpr auto OMEGA = static_cast<size_t>(Vhvdc3InternalVariables::OMEGA);
        static constexpr auto XL    = static_cast<size_t>(Vhvdc3InternalVariables::XL);
        static constexpr auto DELTA = static_cast<size_t>(Vhvdc3InternalVariables::DELTA);
        static constexpr auto IG    = static_cast<size_t>(Vhvdc3InternalVariables::IG);
        static constexpr auto ID1   = static_cast<size_t>(Vhvdc3InternalVariables::ID1);
        static constexpr auto ID2   = static_cast<size_t>(Vhvdc3InternalVariables::ID2);
        static constexpr auto ED1   = static_cast<size_t>(Vhvdc3InternalVariables::ED1);
        static constexpr auto ED2   = static_cast<size_t>(Vhvdc3InternalVariables::ED2);
        static constexpr auto EQ1   = static_cast<size_t>(Vhvdc3InternalVariables::EQ1);
        static constexpr auto EQ2   = static_cast<size_t>(Vhvdc3InternalVariables::EQ2);
        static constexpr auto SB1   = static_cast<size_t>(Vhvdc3InternalVariables::SB1);
        static constexpr auto SB2   = static_cast<size_t>(Vhvdc3InternalVariables::SB2);

        static constexpr auto PREF   = static_cast<size_t>(Vhvdc3ExternalVariables::PREF);
        static constexpr auto UDCREF = static_cast<size_t>(Vhvdc3ExternalVariables::UDCREF);
        static constexpr auto VQREF1 = static_cast<size_t>(Vhvdc3ExternalVariables::VQREF1);
        static constexpr auto VQREF2 = static_cast<size_t>(Vhvdc3ExternalVariables::VQREF2);
        static constexpr auto QREF1  = static_cast<size_t>(Vhvdc3ExternalVariables::QREF1);
        static constexpr auto VAUX1  = static_cast<size_t>(Vhvdc3ExternalVariables::VAUX1);
        static constexpr auto VAUX2  = static_cast<size_t>(Vhvdc3ExternalVariables::VAUX2);
        static constexpr auto FREQ1  = static_cast<size_t>(Vhvdc3ExternalVariables::FREQ1);
        static constexpr auto VR1    = static_cast<size_t>(Vhvdc3ExternalVariables::VR1);
        static constexpr auto VI1    = static_cast<size_t>(Vhvdc3ExternalVariables::VI1);
        static constexpr auto VR2    = static_cast<size_t>(Vhvdc3ExternalVariables::VR2);
        static constexpr auto VI2    = static_cast<size_t>(Vhvdc3ExternalVariables::VI2);

        static constexpr auto IR1 = static_cast<size_t>(Vhvdc3CouplingTerms::IR1);
        static constexpr auto II1 = static_cast<size_t>(Vhvdc3CouplingTerms::II1);
        static constexpr auto IR2 = static_cast<size_t>(Vhvdc3CouplingTerms::IR2);
        static constexpr auto II2 = static_cast<size_t>(Vhvdc3CouplingTerms::II2);

        /// Fourth power of the smallest voltage that divides a power
        static constexpr RealT VOLTAGE_FLOOR4       = static_cast<RealT>(1.0e-11);
        /// Knee of the squared active current at zero
        static constexpr RealT CURRENT_KNEE         = static_cast<RealT>(1.0e-12);
        /// Knee of a limiter
        static constexpr RealT HINGE_KNEE           = static_cast<RealT>(1.0e-7);
        /// Rate that a disabled rate limiter does not reach
        static constexpr RealT RATE_UNLIMITED       = static_cast<RealT>(1.0e4);
        /// Time constant of a rate limiter that follows its input
        static constexpr RealT RATE_TIME            = static_cast<RealT>(0.01);
        /// Smallest gain of the active power limiter
        static constexpr RealT LIMITER_GAIN_MINIMUM = static_cast<RealT>(1.0e-6);

      public:
        static constexpr const auto& manifest = VHVDC3_MANIFEST;

        explicit Vhvdc3(const ModelDataT& data);
        ~Vhvdc3() override;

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

        __attribute__((always_inline)) inline ScalarT voltage(ScalarT vr, ScalarT vi) const;
        __attribute__((always_inline)) inline ScalarT axis(ScalarT v, ScalarT vt, ScalarT forming) const;
        __attribute__((always_inline)) inline ScalarT realCurrent(ScalarT der, ScalarT dei) const;
        __attribute__((always_inline)) inline ScalarT imaginaryCurrent(ScalarT der, ScalarT dei) const;
        __attribute__((always_inline)) inline ScalarT dcPower(ScalarT p) const;
        __attribute__((always_inline)) inline ScalarT converterCurrent(ScalarT p, ScalarT u) const;
        __attribute__((always_inline)) inline ScalarT chopperCurrent(ScalarT sch, ScalarT u) const;
        __attribute__((always_inline)) inline ScalarT powerLimit(ScalarT vm1, ScalarT vm2) const;
        __attribute__((always_inline)) inline ScalarT frequencyResponse(ScalarT wm) const;
        __attribute__((always_inline)) inline ScalarT hinge(ScalarT x) const;
        __attribute__((always_inline)) inline ScalarT limiterFrequency(ScalarT pf, ScalarT xl, ScalarT plim) const;
        __attribute__((always_inline)) inline ScalarT capability(ScalarT ia, RealT iq3, RealT kq2, RealT kq1) const;
        __attribute__((always_inline)) inline ScalarT circleDrop(ScalarT ia) const;
        __attribute__((always_inline)) inline ScalarT reactiveReference(ScalarT xref, ScalarT vaux, ScalarT vm, ScalarT pm, ScalarT qm) const;
        __attribute__((always_inline)) inline ScalarT reactiveError(ScalarT qsel, ScalarT qm) const;
        __attribute__((always_inline)) inline ScalarT blocking(ScalarT vt, ScalarT sb, RealT mask, RealT vblk) const;
        template <typename LowerT, typename UpperT>
        __attribute__((always_inline)) inline ScalarT limit(ScalarT x, LowerT lower, UpperT upper) const;
        template <typename LowerT, typename UpperT>
        __attribute__((always_inline)) inline ScalarT integrator(ScalarT rate, ScalarT x, LowerT lower, UpperT upper) const;

        RealT ir1_{ZERO<RealT>};
        RealT ii1_{ZERO<RealT>};
        RealT ir2_{ZERO<RealT>};
        RealT ii2_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT udcref_{ZERO<RealT>};
        RealT vqref1_{ZERO<RealT>};
        RealT vqref2_{ZERO<RealT>};
        RealT qref1_{ZERO<RealT>};
        RealT vaux1_{ZERO<RealT>};
        RealT vaux2_{ZERO<RealT>};
        RealT freq1_{ONE<RealT>};
        RealT MWRate_{static_cast<RealT>(1000.0)};
        bool  GFMflag_{false};
        RealT Vdcrated_{static_cast<RealT>(525.0)};
        RealT Rdc_{static_cast<RealT>(3.0)};
        RealT Ldc_{static_cast<RealT>(129.3)};
        RealT Cdc_{static_cast<RealT>(221.7)};
        RealT Effrec_{static_cast<RealT>(0.99)};
        RealT Effinv_{static_cast<RealT>(0.99)};
        RealT Rchop_{ONE<RealT>};
        RealT Vchopon_{static_cast<RealT>(1.1)};
        RealT Vchopoff_{static_cast<RealT>(1.05)};
        RealT Tdiss_{static_cast<RealT>(60.0)};
        RealT ECHmax_{static_cast<RealT>(2000.0)};
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Qdrp_{static_cast<RealT>(0.05)};
        RealT K_pv_{ONE<RealT>};
        RealT K_iv_{static_cast<RealT>(30.0)};
        RealT Idmax_{static_cast<RealT>(1.1)};
        RealT Idmin_{static_cast<RealT>(-1.1)};
        RealT Iqmax_{static_cast<RealT>(1.1)};
        RealT Iqmin_{static_cast<RealT>(-1.1)};
        RealT Tg_r_{static_cast<RealT>(0.005)};
        RealT kpw_{ZERO<RealT>};
        RealT kiw_{ZERO<RealT>};
        RealT Drp_{static_cast<RealT>(0.005)};
        RealT d_{ONE<RealT>};
        RealT M_{ZERO<RealT>};
        RealT kplim_{static_cast<RealT>(0.01)};
        RealT kilim_{static_cast<RealT>(0.1)};
        RealT dbdup_{static_cast<RealT>(0.0006)};
        RealT dbddn_{static_cast<RealT>(0.0006)};
        RealT Drpup_{ZERO<RealT>};
        RealT Drpdn_{static_cast<RealT>(20.0)};
        RealT dPmax_{ZERO<RealT>};
        RealT dPmin_{ZERO<RealT>};
        RealT Pmin_{static_cast<RealT>(-1.1)};
        RealT Pmax_{static_cast<RealT>(1.1)};
        RealT P1_{static_cast<RealT>(0.2)};
        RealT P2_{static_cast<RealT>(0.5)};
        RealT P3_{static_cast<RealT>(0.8)};
        RealT P4_{static_cast<RealT>(1.1)};
        RealT V1_{static_cast<RealT>(0.2)};
        RealT V2_{static_cast<RealT>(0.5)};
        RealT V3_{static_cast<RealT>(0.8)};
        RealT V4_{static_cast<RealT>(0.9)};
        RealT V5_{static_cast<RealT>(1.2)};
        RealT V6_{static_cast<RealT>(1.3)};
        RealT kpp_ir_{static_cast<RealT>(0.1)};
        RealT kip_ir_{static_cast<RealT>(10.0)};
        RealT kpp_i_{static_cast<RealT>(2.0)};
        RealT kip_i_{static_cast<RealT>(10.0)};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT Tq_{static_cast<RealT>(0.02)};
        RealT Tp_{static_cast<RealT>(0.02)};
        RealT Kc_{ZERO<RealT>};
        RealT dbd1_{ZERO<RealT>};
        RealT Kpv_{ZERO<RealT>};
        RealT Kiv_{static_cast<RealT>(5.0)};
        IdxT  RefFlag_{0};
        RealT dbd2_{ZERO<RealT>};
        RealT Kpq_{static_cast<RealT>(0.1)};
        RealT Kiq_{static_cast<RealT>(10.0)};
        RealT dQmax_{ZERO<RealT>};
        RealT dQmin_{ZERO<RealT>};
        RealT Imax_{static_cast<RealT>(1.2)};
        RealT Ipmax1_{ONE<RealT>};
        RealT Ipmax2_{static_cast<RealT>(0.6)};
        RealT Ipmax3_{static_cast<RealT>(0.3)};
        RealT Iqmax2_{static_cast<RealT>(0.6)};
        RealT Iqmax3_{static_cast<RealT>(0.6)};
        RealT Iqmin2_{static_cast<RealT>(-0.6)};
        RealT Iqmin3_{static_cast<RealT>(-0.6)};
        RealT Vblkf_{ZERO<RealT>};
        RealT Vblkt_{ZERO<RealT>};
        RealT Vunblk_{static_cast<RealT>(0.9)};
        RealT plldelay_{static_cast<RealT>(0.05)};
        RealT Te_{static_cast<RealT>(0.01)};
        RealT Rfilt_{ZERO<RealT>};
        RealT Xfilt_{static_cast<RealT>(0.15)};

        /// Derived from the parameters and the initial operating point
        RealT s_form_{ZERO<RealT>};
        RealT s_follow_{ZERO<RealT>};
        RealT ibase_{ZERO<RealT>};
        RealT rline_{ZERO<RealT>};
        RealT wl_{ZERO<RealT>};
        RealT wc_{ZERO<RealT>};
        RealT kloss_{ZERO<RealT>};
        RealT gch_{ZERO<RealT>};
        RealT kch_{ZERO<RealT>};
        RealT g_{ZERO<RealT>};
        RealT b_{ZERO<RealT>};
        RealT omega0_{ZERO<RealT>};
        RealT kpower_{ZERO<RealT>};
        RealT kreactive_{ZERO<RealT>};
        RealT kvoltage_{ZERO<RealT>};
        RealT kdroop_{ZERO<RealT>};
        RealT komega_{ZERO<RealT>};
        RealT kwind_{ZERO<RealT>};
        RealT kdelta_{ZERO<RealT>};
        RealT td1_{ZERO<RealT>};
        RealT tq1_{ZERO<RealT>};
        RealT slim_{ZERO<RealT>};
        RealT klim_{ZERO<RealT>};
        RealT s_omega_{ZERO<RealT>};
        RealT s_volt_{ZERO<RealT>};
        RealT s_pf_{ZERO<RealT>};
        RealT s_q_{ZERO<RealT>};
        RealT rpmin_{ZERO<RealT>};
        RealT rpmax_{ZERO<RealT>};
        RealT rqmin_{ZERO<RealT>};
        RealT rqmax_{ZERO<RealT>};
        RealT kblk_{ZERO<RealT>};
        RealT s_b1_{ZERO<RealT>};
        RealT s_b2_{ZERO<RealT>};
        RealT dlo_{ZERO<RealT>};
        RealT kxp1_{ZERO<RealT>};
        RealT kxp2_{ZERO<RealT>};
        RealT kxi1_{ZERO<RealT>};
        RealT kxi2_{ZERO<RealT>};
        RealT iq1max_{ZERO<RealT>};
        RealT iq3max_{ZERO<RealT>};
        RealT iq3min_{ZERO<RealT>};
        RealT kq1max_{ZERO<RealT>};
        RealT kq2max_{ZERO<RealT>};
        RealT kq1min_{ZERO<RealT>};
        RealT kq2min_{ZERO<RealT>};
        RealT slope1_{ZERO<RealT>};
        RealT slope2_{ZERO<RealT>};
        RealT slope3_{ZERO<RealT>};
        RealT slope4_{ZERO<RealT>};
        RealT slope5_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
