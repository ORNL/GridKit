/**
 * @file Vhvdca1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the VHVDCA1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDCA1/Vhvdca1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Vhvdca1`.
      enum class Vhvdca1InternalVariables : size_t
      {
        U1,     ///< \f$u_1\f$ DC voltage of converter 1
        U2,     ///< \f$u_2\f$ DC voltage of converter 2
        UC,     ///< \f$u_C\f$ DC voltage at the middle of the line
        IL1,    ///< \f$i_{L1}\f$ DC current of the inductance of side 1
        IL2,    ///< \f$i_{L2}\f$ DC current of the inductance of side 2
        ECH,    ///< \f$E_\mathrm{CH}\f$ Chopper energy
        XFB,    ///< \f$x_\mathrm{fb}\f$ Chopper current feedback
        XCH,    ///< \f$x_\mathrm{CH}\f$ Chopper integrator
        DELTA1, ///< \f$\delta_1\f$ PLL angle of side 1
        DELTA2, ///< \f$\delta_2\f$ PLL angle of side 2
        XV1,    ///< \f$x_{V1}\f$ Voltage control integrator of side 1
        XV2,    ///< \f$x_{V2}\f$ Voltage control integrator of side 2
        QR1,    ///< \f$Q_{R1}\f$ Ramp-limited reactive power reference of side 1, or power-factor order with $M_1 = 2$
        QR2,    ///< \f$Q_{R2}\f$ Ramp-limited reactive power reference of side 2, or power-factor order with $M_2 = 2$
        VM1,    ///< \f$V_{M1}\f$ Filtered voltage of bus 1
        VM2,    ///< \f$V_{M2}\f$ Filtered voltage of bus 2
        PM1,    ///< \f$P_{M1}\f$ Filtered active power into bus 1
        PM2,    ///< \f$P_{M2}\f$ Filtered active power into bus 2
        XD,     ///< \f$x_D\f$ DC voltage control integrator of side c
        IFILT,  ///< \f$I_F\f$ Filtered active current of side c
        XQ1,    ///< \f$x_{Q1}\f$ Reactive current integrator of side 1, or island voltage control integrator with $s_I = 1$
        XQ2,    ///< \f$x_{Q2}\f$ Reactive current integrator of side 2
        VL1,    ///< \f$V_{L1}\f$ Slow filtered voltage of bus 1
        VL2,    ///< \f$V_{L2}\f$ Slow filtered voltage of bus 2
        VS1,    ///< \f$V_{S1}\f$ Second filtered voltage of bus 1, or third with $s_I = 1$
        VS2,    ///< \f$V_{S2}\f$ Second filtered voltage of bus 2
        VT1,    ///< \f$V_{T1}\f$ First filtered voltage of bus 1
        VT2,    ///< \f$V_{T2}\f$ First filtered voltage of bus 2
        IDMAX1, ///< \f$I_{d1}^{\max}\f$ Maximum active current of side 1
        IDMAX2, ///< \f$I_{d2}^{\max}\f$ Maximum active current of side 2
        EX,     ///< \f$E_X\f$ Island current control integrator
        XX,     ///< \f$x_X\f$ Filtered island current error
        IDMIN2, ///< \f$I_{d2}^{\min}\f$ Minimum active current of side 2
        XP,     ///< \f$x_P\f$ Active power integrator
        PR,     ///< \f$P_R\f$ Ramp-limited active power reference
        SA1,    ///< \f$s_{A1}\f$ First freeze logic of side 1
        SA2,    ///< \f$s_{A2}\f$ First freeze logic of side 2
        SB1,    ///< \f$s_{B1}\f$ Second freeze logic of side 1
        SB2,    ///< \f$s_{B2}\f$ Second freeze logic of side 2
        S,      ///< \f$s\f$ Trip command
        LOSS1,  ///< \f$P_{\mathrm{loss}1}\f$ Loss of converter 1
        LOSS2,  ///< \f$P_{\mathrm{loss}2}\f$ Loss of converter 2
      };

      /// External variables of a `Vhvdca1`.
      enum class Vhvdca1ExternalVariables : size_t
      {
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active power reference of side 2 on system base
        UDCREF, ///< \f$U^\mathrm{ref}\f$ DC voltage reference
        VREF1,  ///< \f$V_1^\mathrm{ref}\f$ Voltage reference of bus 1
        VREF2,  ///< \f$V_2^\mathrm{ref}\f$ Voltage reference of bus 2
        QREF1,  ///< \f$Q_1^\mathrm{ref}\f$ Reactive power reference of side 1 on system base
        QREF2,  ///< \f$Q_2^\mathrm{ref}\f$ Reactive power reference of side 2 on system base
        QPREF1, ///< \f$\rho_1^\mathrm{ref}\f$ Reference of Q over the magnitude of P, side 1
        QPREF2, ///< \f$\rho_2^\mathrm{ref}\f$ Reference of Q over the magnitude of P, side 2
        VR1,    ///< \f$V_{r1}\f$ Voltage of bus 1, real component
        VI1,    ///< \f$V_{i1}\f$ Voltage of bus 1, imaginary component
        VR2,    ///< \f$V_{r2}\f$ Voltage of bus 2, real component
        VI2,    ///< \f$V_{i2}\f$ Voltage of bus 2, imaginary component
      };

      /// Coupling terms of a `Vhvdca1`.
      enum class Vhvdca1CouplingTerms : size_t
      {
        IR1, ///< \f$I_{r1}\f$ Current into the bus, real component, bus 1 (system base)
        II1, ///< \f$I_{i1}\f$ Current into the bus, imaginary component, bus 1 (system base)
        IR2, ///< \f$I_{r2}\f$ Current into the bus, real component, bus 2 (system base)
        II2, ///< \f$I_{i2}\f$ Current into the bus, imaginary component, bus 2 (system base)
      };

      /**
       * @brief Generic VSC DC line with interconnection and islanded operation.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Vhvdca1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::in_service_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Vhvdca1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Vhvdca1, Vhvdca1Data>;

        static constexpr auto U1     = static_cast<size_t>(Vhvdca1InternalVariables::U1);
        static constexpr auto U2     = static_cast<size_t>(Vhvdca1InternalVariables::U2);
        static constexpr auto UC     = static_cast<size_t>(Vhvdca1InternalVariables::UC);
        static constexpr auto IL1    = static_cast<size_t>(Vhvdca1InternalVariables::IL1);
        static constexpr auto IL2    = static_cast<size_t>(Vhvdca1InternalVariables::IL2);
        static constexpr auto ECH    = static_cast<size_t>(Vhvdca1InternalVariables::ECH);
        static constexpr auto XFB    = static_cast<size_t>(Vhvdca1InternalVariables::XFB);
        static constexpr auto XCH    = static_cast<size_t>(Vhvdca1InternalVariables::XCH);
        static constexpr auto DELTA1 = static_cast<size_t>(Vhvdca1InternalVariables::DELTA1);
        static constexpr auto DELTA2 = static_cast<size_t>(Vhvdca1InternalVariables::DELTA2);
        static constexpr auto XV1    = static_cast<size_t>(Vhvdca1InternalVariables::XV1);
        static constexpr auto XV2    = static_cast<size_t>(Vhvdca1InternalVariables::XV2);
        static constexpr auto QR1    = static_cast<size_t>(Vhvdca1InternalVariables::QR1);
        static constexpr auto QR2    = static_cast<size_t>(Vhvdca1InternalVariables::QR2);
        static constexpr auto VM1    = static_cast<size_t>(Vhvdca1InternalVariables::VM1);
        static constexpr auto VM2    = static_cast<size_t>(Vhvdca1InternalVariables::VM2);
        static constexpr auto PM1    = static_cast<size_t>(Vhvdca1InternalVariables::PM1);
        static constexpr auto PM2    = static_cast<size_t>(Vhvdca1InternalVariables::PM2);
        static constexpr auto XD     = static_cast<size_t>(Vhvdca1InternalVariables::XD);
        static constexpr auto IFILT  = static_cast<size_t>(Vhvdca1InternalVariables::IFILT);
        static constexpr auto XQ1    = static_cast<size_t>(Vhvdca1InternalVariables::XQ1);
        static constexpr auto XQ2    = static_cast<size_t>(Vhvdca1InternalVariables::XQ2);
        static constexpr auto VL1    = static_cast<size_t>(Vhvdca1InternalVariables::VL1);
        static constexpr auto VL2    = static_cast<size_t>(Vhvdca1InternalVariables::VL2);
        static constexpr auto VS1    = static_cast<size_t>(Vhvdca1InternalVariables::VS1);
        static constexpr auto VS2    = static_cast<size_t>(Vhvdca1InternalVariables::VS2);
        static constexpr auto VT1    = static_cast<size_t>(Vhvdca1InternalVariables::VT1);
        static constexpr auto VT2    = static_cast<size_t>(Vhvdca1InternalVariables::VT2);
        static constexpr auto IDMAX1 = static_cast<size_t>(Vhvdca1InternalVariables::IDMAX1);
        static constexpr auto IDMAX2 = static_cast<size_t>(Vhvdca1InternalVariables::IDMAX2);
        static constexpr auto EX     = static_cast<size_t>(Vhvdca1InternalVariables::EX);
        static constexpr auto XX     = static_cast<size_t>(Vhvdca1InternalVariables::XX);
        static constexpr auto IDMIN2 = static_cast<size_t>(Vhvdca1InternalVariables::IDMIN2);
        static constexpr auto XP     = static_cast<size_t>(Vhvdca1InternalVariables::XP);
        static constexpr auto PR     = static_cast<size_t>(Vhvdca1InternalVariables::PR);
        static constexpr auto SA1    = static_cast<size_t>(Vhvdca1InternalVariables::SA1);
        static constexpr auto SA2    = static_cast<size_t>(Vhvdca1InternalVariables::SA2);
        static constexpr auto SB1    = static_cast<size_t>(Vhvdca1InternalVariables::SB1);
        static constexpr auto SB2    = static_cast<size_t>(Vhvdca1InternalVariables::SB2);
        static constexpr auto S      = static_cast<size_t>(Vhvdca1InternalVariables::S);
        static constexpr auto LOSS1  = static_cast<size_t>(Vhvdca1InternalVariables::LOSS1);
        static constexpr auto LOSS2  = static_cast<size_t>(Vhvdca1InternalVariables::LOSS2);

        static constexpr auto PREF   = static_cast<size_t>(Vhvdca1ExternalVariables::PREF);
        static constexpr auto UDCREF = static_cast<size_t>(Vhvdca1ExternalVariables::UDCREF);
        static constexpr auto VREF1  = static_cast<size_t>(Vhvdca1ExternalVariables::VREF1);
        static constexpr auto VREF2  = static_cast<size_t>(Vhvdca1ExternalVariables::VREF2);
        static constexpr auto QREF1  = static_cast<size_t>(Vhvdca1ExternalVariables::QREF1);
        static constexpr auto QREF2  = static_cast<size_t>(Vhvdca1ExternalVariables::QREF2);
        static constexpr auto QPREF1 = static_cast<size_t>(Vhvdca1ExternalVariables::QPREF1);
        static constexpr auto QPREF2 = static_cast<size_t>(Vhvdca1ExternalVariables::QPREF2);
        static constexpr auto VR1    = static_cast<size_t>(Vhvdca1ExternalVariables::VR1);
        static constexpr auto VI1    = static_cast<size_t>(Vhvdca1ExternalVariables::VI1);
        static constexpr auto VR2    = static_cast<size_t>(Vhvdca1ExternalVariables::VR2);
        static constexpr auto VI2    = static_cast<size_t>(Vhvdca1ExternalVariables::VI2);

        static constexpr auto IR1 = static_cast<size_t>(Vhvdca1CouplingTerms::IR1);
        static constexpr auto II1 = static_cast<size_t>(Vhvdca1CouplingTerms::II1);
        static constexpr auto IR2 = static_cast<size_t>(Vhvdca1CouplingTerms::IR2);
        static constexpr auto II2 = static_cast<size_t>(Vhvdca1CouplingTerms::II2);

        /// Fourth power of the DC voltage below which the converter current vanishes
        static constexpr RealT VOLTAGE_FLOOR4      = static_cast<RealT>(1.0e-9);
        /// Knee of a squared current or voltage at zero
        static constexpr RealT CURRENT_KNEE        = static_cast<RealT>(1.0e-12);
        /// Knee of the positive part at zero
        static constexpr RealT HINGE_KNEE          = static_cast<RealT>(1.0e-7);
        /// Smallest voltage that divides a power reference
        static constexpr RealT VOLTAGE_MINIMUM     = static_cast<RealT>(0.01);
        /// Smallest converter capacitance in microfarad
        static constexpr RealT CAPACITANCE_MINIMUM = static_cast<RealT>(5.0);
        /// Smallest resistance of a line without inductance in ohm
        static constexpr RealT RESISTANCE_MINIMUM  = static_cast<RealT>(0.01);
        /// Rate that a disabled rate limiter does not reach
        static constexpr RealT RATE_UNLIMITED      = static_cast<RealT>(1.0e4);
        /// Time constant of a rate limiter that follows its input
        static constexpr RealT RATE_TIME           = static_cast<RealT>(0.01);

      public:
        static constexpr const auto& manifest = VHVDCA1_MANIFEST;

        explicit Vhvdca1(const ModelDataT& data);
        ~Vhvdca1() override;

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
        __attribute__((always_inline)) inline ScalarT converterCurrent(ScalarT u, ScalarT p, ScalarT loss, ScalarT on) const;
        __attribute__((always_inline)) inline ScalarT online(ScalarT s) const;
        __attribute__((always_inline)) inline ScalarT chopperCurrent(ScalarT u2, ScalarT xch, ScalarT xfb, ScalarT on) const;
        __attribute__((always_inline)) inline ScalarT converterLoss(ScalarT id, RealT a, RealT b, RealT c) const;
        __attribute__((always_inline)) inline ScalarT currentTable(ScalarT vt, RealT first, const std::array<RealT, 6>& v, const std::array<RealT, 6>& m) const;
        __attribute__((always_inline)) inline ScalarT upperCurrent(ScalarT yv2, ScalarT u2) const;
        __attribute__((always_inline)) inline ScalarT lowerCurrent(ScalarT yv2, ScalarT u2) const;
        __attribute__((always_inline)) inline ScalarT reactiveInput(ScalarT ev, ScalarT rho, RealT s_v, RealT s_f, RealT db, RealT zmin, RealT zmax) const;
        __attribute__((always_inline)) inline ScalarT reactiveSetpoint(ScalarT qref, ScalarT z, ScalarT pm, RealT s_f, RealT qmin, RealT qmax) const;
        __attribute__((always_inline)) inline ScalarT hinge(ScalarT x) const;
        template <typename LowerT, typename UpperT>
        __attribute__((always_inline)) inline ScalarT limit(ScalarT x, LowerT lower, UpperT upper) const;
        __attribute__((always_inline)) inline ScalarT voltageSupport(ScalarT ea, RealT gain, RealT db, RealT iq) const;
        __attribute__((always_inline)) inline ScalarT reactiveCurrent(ScalarT order, ScalarT support, RealT ic, RealT iq) const;
        __attribute__((always_inline)) inline ScalarT voltageError(ScalarT u1, ScalarT u2, ScalarT udcref) const;
        __attribute__((always_inline)) inline ScalarT voltageOrder(ScalarT eu, ScalarT xd, ScalarT ifilt) const;
        __attribute__((always_inline)) inline ScalarT currentScale(ScalarT id, ScalarT iq, RealT s_n, RealT imax) const;
        __attribute__((always_inline)) inline ScalarT converterVoltage(ScalarT xx, ScalarT ex) const;
        template <typename LowerT, typename UpperT>
        __attribute__((always_inline)) inline ScalarT integrator(ScalarT rate, ScalarT x, LowerT lower, UpperT upper) const;
        __attribute__((always_inline)) inline ScalarT freeze(ScalarT p, ScalarT s, RealT rate) const;

        RealT ir1_{ZERO<RealT>};
        RealT ii1_{ZERO<RealT>};
        RealT ir2_{ZERO<RealT>};
        RealT ii2_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT udcref_{ZERO<RealT>};
        RealT vref1_{ZERO<RealT>};
        RealT vref2_{ZERO<RealT>};
        RealT qref1_{ZERO<RealT>};
        RealT qref2_{ZERO<RealT>};
        RealT qpref1_{ZERO<RealT>};
        RealT qpref2_{ZERO<RealT>};
        RealT Rdc_{static_cast<RealT>(3.0)};
        RealT ACMVABase1_{static_cast<RealT>(1000.0)};
        RealT Aloss1_{static_cast<RealT>(2000.0)};
        RealT Bloss1_{static_cast<RealT>(2.0)};
        RealT Pminloss1_{ZERO<RealT>};
        RealT ACMVABase2_{static_cast<RealT>(1000.0)};
        RealT Aloss2_{static_cast<RealT>(2000.0)};
        RealT Bloss2_{static_cast<RealT>(2.0)};
        RealT Pminloss2_{ZERO<RealT>};
        bool  OpMode_{false};
        IdxT  Qmode1Flag_{0};
        IdxT  Qmode2Flag_{0};
        RealT TPLLsync_{static_cast<RealT>(0.05)};
        RealT R1a_{static_cast<RealT>(0.1)};
        RealT X1a_{static_cast<RealT>(0.1)};
        RealT Vdcrated_{static_cast<RealT>(525.0)};
        RealT Ldc_{static_cast<RealT>(129.3)};
        RealT Cdc_{static_cast<RealT>(140.5)};
        RealT C1_{static_cast<RealT>(221.7)};
        RealT C2_{static_cast<RealT>(221.7)};
        RealT Tvac1f2_{static_cast<RealT>(0.02)};
        RealT TId1f_{static_cast<RealT>(0.02)};
        RealT Tvf1long_{static_cast<RealT>(60.0)};
        RealT Tuq1_{static_cast<RealT>(10.0)};
        RealT DIq1ctrlmax_{static_cast<RealT>(0.3)};
        RealT Iq1ctrlmax_{static_cast<RealT>(0.35)};
        RealT Iq1max_{static_cast<RealT>(1.1)};
        RealT Kvac1dyn_{ONE<RealT>};
        RealT dbVac1dyn_{static_cast<RealT>(0.1)};
        RealT dVac1th1_{static_cast<RealT>(0.1)};
        RealT Tdrop11_{static_cast<RealT>(0.01)};
        RealT dbVdc1_{static_cast<RealT>(0.01)};
        RealT KVdc1dyn_{static_cast<RealT>(6.0)};
        RealT KpVdc1_{static_cast<RealT>(4.0)};
        RealT KiVdc1_{static_cast<RealT>(0.05)};
        RealT DId1ctrlmax_{static_cast<RealT>(0.3)};
        RealT Id1refrateup_{static_cast<RealT>(9.0)};
        RealT Id1refratedown_{static_cast<RealT>(-9999.0)};
        RealT TVac1_{static_cast<RealT>(0.02)};
        RealT TP1_{static_cast<RealT>(0.5)};
        RealT Tpf1order_{ONE<RealT>};
        RealT dbVac1_{ZERO<RealT>};
        RealT DVac1max_{static_cast<RealT>(0.2)};
        RealT Kiu1_{static_cast<RealT>(20.0)};
        RealT Kdroop1_{static_cast<RealT>(0.1)};
        RealT dVac1th2_{static_cast<RealT>(0.18)};
        RealT Tdrop12_{static_cast<RealT>(0.15)};
        RealT pf1min_{static_cast<RealT>(0.9)};
        RealT pf1max_{ONE<RealT>};
        RealT Qac1max_{static_cast<RealT>(0.33)};
        RealT Qac1min_{static_cast<RealT>(-0.33)};
        RealT Qac1refrateup_{static_cast<RealT>(9999.0)};
        RealT Qac1refratedown_{static_cast<RealT>(-9999.0)};
        RealT Ic1max_{static_cast<RealT>(1.1)};
        RealT Tvac1f1_{static_cast<RealT>(0.04)};
        RealT Vac1X1_{ZERO<RealT>};
        RealT Id1maxY1AC_{static_cast<RealT>(0.2)};
        RealT Vac1X2_{static_cast<RealT>(0.5)};
        RealT Id1maxY2AC_{static_cast<RealT>(0.2)};
        RealT Vac1X3_{static_cast<RealT>(0.85)};
        RealT Id1maxY3AC_{static_cast<RealT>(1.1)};
        RealT Vac1X4_{static_cast<RealT>(2.0)};
        RealT Id1maxY4AC_{static_cast<RealT>(1.1)};
        RealT Vac1X5_{static_cast<RealT>(2.1)};
        RealT Id1maxY5AC_{static_cast<RealT>(1.1)};
        RealT Vac1X6_{static_cast<RealT>(2.2)};
        RealT Id1maxY6AC_{static_cast<RealT>(1.1)};
        RealT TVac1f3_{static_cast<RealT>(0.001)};
        RealT KpVac1w_{static_cast<RealT>(4.0)};
        RealT KiVac1w_{static_cast<RealT>(2.0)};
        RealT Iq1ctrlmaxw_{static_cast<RealT>(0.3)};
        RealT KVac1fw_{static_cast<RealT>(3.0)};
        RealT Iq1maxw_{static_cast<RealT>(1.1)};
        RealT TIq1fw_{static_cast<RealT>(0.02)};
        RealT KpIac1w_{static_cast<RealT>(0.25)};
        RealT KiIac1w_{static_cast<RealT>(2.0)};
        RealT Vc1minw_{static_cast<RealT>(-0.1)};
        RealT Vc1maxw_{static_cast<RealT>(1.3)};
        RealT Vdc2CHon_{static_cast<RealT>(1.035)};
        RealT KVdc2CH_{static_cast<RealT>(-20.0)};
        RealT TVdc2CH_{static_cast<RealT>(0.025)};
        RealT Idc2CHmax_{static_cast<RealT>(1.4)};
        RealT KIdc2CH_{static_cast<RealT>(0.9)};
        RealT TIdc2CH_{static_cast<RealT>(0.15)};
        RealT InomCH_{static_cast<RealT>(1.8)};
        RealT ECHmax_{static_cast<RealT>(2142.2)};
        RealT Tvac2f2_{static_cast<RealT>(0.02)};
        RealT TId2f_{static_cast<RealT>(0.02)};
        RealT Tvf2long_{static_cast<RealT>(60.0)};
        RealT Tuq2_{static_cast<RealT>(10.0)};
        RealT DIq2ctrlmax_{static_cast<RealT>(0.3)};
        RealT Iq2ctrlmax_{static_cast<RealT>(0.35)};
        RealT Iq2max_{static_cast<RealT>(1.1)};
        RealT Kvac2dyn_{ONE<RealT>};
        RealT dbVac2dyn_{static_cast<RealT>(0.1)};
        RealT dVac2th1_{static_cast<RealT>(0.1)};
        RealT Tdrop21_{static_cast<RealT>(0.01)};
        RealT dbVdc2_{static_cast<RealT>(0.01)};
        RealT KVdc2dyn_{static_cast<RealT>(6.0)};
        RealT KpVdc2_{static_cast<RealT>(4.0)};
        RealT KiVdc2_{static_cast<RealT>(0.05)};
        RealT DId2ctrlmax_{static_cast<RealT>(0.3)};
        RealT Id2refrateup_{static_cast<RealT>(9.0)};
        RealT Id2refratedown_{static_cast<RealT>(-9999.0)};
        RealT Tpac2_{static_cast<RealT>(20.0)};
        RealT Pac2refrateup_{static_cast<RealT>(9999.0)};
        RealT Pac2refratedown_{static_cast<RealT>(-9999.0)};
        RealT TVac2_{static_cast<RealT>(0.02)};
        RealT TP2_{static_cast<RealT>(0.5)};
        RealT Tpf2order_{ONE<RealT>};
        RealT dbVac2_{ZERO<RealT>};
        RealT DVac2max_{static_cast<RealT>(0.2)};
        RealT Kiu2_{static_cast<RealT>(20.0)};
        RealT Kdroop2_{static_cast<RealT>(0.1)};
        RealT dVac2th2_{static_cast<RealT>(0.18)};
        RealT Tdrop22_{static_cast<RealT>(0.15)};
        RealT pf2min_{static_cast<RealT>(0.9)};
        RealT pf2max_{ONE<RealT>};
        RealT Qac2max_{static_cast<RealT>(0.33)};
        RealT Qac2min_{static_cast<RealT>(-0.33)};
        RealT Qac2refrateup_{static_cast<RealT>(9999.0)};
        RealT Qac2refratedown_{static_cast<RealT>(-9999.0)};
        RealT Ic2max_{static_cast<RealT>(1.1)};
        RealT Tvac2f1_{static_cast<RealT>(0.04)};
        RealT Vac2X1_{ZERO<RealT>};
        RealT Id2maxY1AC_{static_cast<RealT>(0.2)};
        RealT Vac2X2_{static_cast<RealT>(0.5)};
        RealT Id2maxY2AC_{static_cast<RealT>(0.2)};
        RealT Vac2X3_{static_cast<RealT>(0.85)};
        RealT Id2maxY3AC_{static_cast<RealT>(1.05)};
        RealT Vac2X4_{static_cast<RealT>(2.0)};
        RealT Id2maxY4AC_{static_cast<RealT>(1.05)};
        RealT Vac2X5_{static_cast<RealT>(2.1)};
        RealT Id2maxY5AC_{static_cast<RealT>(1.05)};
        RealT Vac2X6_{static_cast<RealT>(2.2)};
        RealT Id2maxY6AC_{static_cast<RealT>(1.05)};
        RealT Vdc2X1min_{static_cast<RealT>(1.05)};
        RealT Id2minY1DC_{static_cast<RealT>(-1.0)};
        RealT Vdc2X2min_{static_cast<RealT>(1.1)};
        RealT Id2minY2DC_{ZERO<RealT>};
        RealT Vdc2X1max_{static_cast<RealT>(0.9)};
        RealT Id2maxY1DC_{ZERO<RealT>};
        RealT Vdc2X2max_{static_cast<RealT>(0.96)};
        RealT Id2maxY2DC_{static_cast<RealT>(1.1)};

        /// Derived from the parameters and the initial operating point
        RealT                s_p_{ZERO<RealT>};
        RealT                s_i_{ZERO<RealT>};
        RealT                s_l_{ZERO<RealT>};
        RealT                s_c_{ZERO<RealT>};
        RealT                s_v1_{ZERO<RealT>};
        RealT                s_v2_{ZERO<RealT>};
        RealT                s_f1_{ZERO<RealT>};
        RealT                s_f2_{ZERO<RealT>};
        RealT                s_n1_{ZERO<RealT>};
        RealT                s_n2_{ZERO<RealT>};
        RealT                ratio2_{ZERO<RealT>};
        RealT                ibase_{ZERO<RealT>};
        RealT                rline_{ZERO<RealT>};
        RealT                wl_{ZERO<RealT>};
        RealT                wc_{ZERO<RealT>};
        RealT                wc1_{ZERO<RealT>};
        RealT                wc2_{ZERO<RealT>};
        RealT                gl_{ZERO<RealT>};
        RealT                kmid_{ZERO<RealT>};
        RealT                ks_{ZERO<RealT>};
        RealT                a1_{ZERO<RealT>};
        RealT                a2_{ZERO<RealT>};
        RealT                b1_{ZERO<RealT>};
        RealT                b2_{ZERO<RealT>};
        RealT                c1_{ZERO<RealT>};
        RealT                c2_{ZERO<RealT>};
        RealT                kdelta_{ZERO<RealT>};
        RealT                kch_{ZERO<RealT>};
        RealT                kech_{ZERO<RealT>};
        RealT                ka1_{ZERO<RealT>};
        RealT                ka2_{ZERO<RealT>};
        RealT                kb1_{ZERO<RealT>};
        RealT                kb2_{ZERO<RealT>};
        RealT                ra1_{ZERO<RealT>};
        RealT                ra2_{ZERO<RealT>};
        RealT                rb1_{ZERO<RealT>};
        RealT                rb2_{ZERO<RealT>};
        RealT                kqi1_{ZERO<RealT>};
        RealT                kiw_{ZERO<RealT>};
        RealT                kpw_{ZERO<RealT>};
        RealT                kfw_{ZERO<RealT>};
        RealT                zmin1_{ZERO<RealT>};
        RealT                zmax1_{ZERO<RealT>};
        RealT                zmin2_{ZERO<RealT>};
        RealT                zmax2_{ZERO<RealT>};
        RealT                tr1_{ZERO<RealT>};
        RealT                tr2_{ZERO<RealT>};
        RealT                rqmin1_{ZERO<RealT>};
        RealT                rqmax1_{ZERO<RealT>};
        RealT                rqmin2_{ZERO<RealT>};
        RealT                rqmax2_{ZERO<RealT>};
        RealT                te1_{ZERO<RealT>};
        RealT                ic1_{ZERO<RealT>};
        RealT                diq1_{ZERO<RealT>};
        RealT                iq1max_{ZERO<RealT>};
        RealT                imax1_{ZERO<RealT>};
        RealT                imax2_{ZERO<RealT>};
        RealT                kpu_{ZERO<RealT>};
        RealT                kiu_{ZERO<RealT>};
        RealT                kfu_{ZERO<RealT>};
        RealT                dbu_{ZERO<RealT>};
        RealT                didmax_{ZERO<RealT>};
        RealT                tf_{ZERO<RealT>};
        RealT                gs_{ZERO<RealT>};
        RealT                bs_{ZERO<RealT>};
        RealT                er0_{ZERO<RealT>};
        RealT                ei0_{ZERO<RealT>};
        std::array<RealT, 6> vtab1_{};
        std::array<RealT, 6> vtab2_{};
        std::array<RealT, 6> mtab1_{};
        std::array<RealT, 6> mtab2_{};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
