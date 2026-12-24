/**
 * @file Vhvdc2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the VHVDC2 VSC DC line model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC2/Vhvdc2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Vhvdc2`.
      enum class Vhvdc2InternalVariables : size_t
      {
        UCAP,   ///< \f$u_C\f$ Voltage of the DC capacitance
        ILINE,  ///< \f$i_L\f$ Current of the DC inductance
        XDCV,   ///< \f$x_U\f$ DC voltage control integrator
        XDCI,   ///< \f$x_I\f$ DC current control integrator
        VM1,    ///< \f$V_{M1}\f$ Filtered voltage of bus 1
        VM2,    ///< \f$V_{M2}\f$ Filtered voltage of bus 2
        XV1,    ///< \f$x_{V1}\f$ Voltage control integrator, bus 1 (component base)
        XV2,    ///< \f$x_{V2}\f$ Voltage control integrator, bus 2 (component base)
        PM1,    ///< \f$P_{M1}\f$ Filtered active power into bus 1 (component base)
        PM2,    ///< \f$P_{M2}\f$ Filtered active power into bus 2 (component base)
        XQ1,    ///< \f$x_{Q1}\f$ Reactive power control integrator, bus 1 (component base)
        XQ2,    ///< \f$x_{Q2}\f$ Reactive power control integrator, bus 2 (component base)
        QM1,    ///< \f$Q_{M1}\f$ Filtered reactive power into bus 1 (component base)
        QM2,    ///< \f$Q_{M2}\f$ Filtered reactive power into bus 2 (component base)
        PRATE,  ///< \f$P_R^\mathrm{ref}\f$ Ramp-limited power reference
        QRATE1, ///< \f$Q_{R1}\f$ Ramp-limited reactive command, bus 1 (component base)
        QRATE2, ///< \f$Q_{R2}\f$ Ramp-limited reactive command, bus 2 (component base)
        VTR1,   ///< \f$V_{Tr1}\f$ Real part of the voltage that converts the power of end 1
        VTR2,   ///< \f$V_{Tr2}\f$ Real part of the voltage that converts the power of end 2
        VTI1,   ///< \f$V_{Ti1}\f$ Imaginary part of the voltage that converts the power of end 1
        VTI2,   ///< \f$V_{Ti2}\f$ Imaginary part of the voltage that converts the power of end 2
        PCAP,   ///< \f$P_\mathrm{lim}\f$ Voltage-dependent power limit
        PDCREF, ///< \f$p_\mathrm{ref}\f$ DC power reference
        BDC,    ///< \f$b\f$ Inverter voltage at zero current reference
        PTR,    ///< \f$p_\mathrm{tr}\f$ DC power reference inside the power-transfer limit
        IDCREF, ///< \f$i_\mathrm{ref}\f$ DC current reference
        UINV,   ///< \f$u_I\f$ DC voltage of the inverter
        IINV,   ///< \f$i_I\f$ DC current of the inverter
        URECT,  ///< \f$u_R\f$ DC voltage of the rectifier
        IRECT,  ///< \f$i_R\f$ DC current of the rectifier
        P1,     ///< \f$P_1\f$ Active power into bus 1 (component base)
        Q1,     ///< \f$Q_1\f$ Reactive power into bus 1 (component base)
        IP1,    ///< \f$I_{p1}\f$ Active current of the capability curve, bus 1 (component base)
        ICIR1,  ///< \f$I_{\mathrm{circ}1}\f$ Reactive current left on the current circle, bus 1 (component base)
        UREF1,  ///< \f$u_{X1}\f$ Reactive control input, bus 1 (component base)
        EQ1,    ///< \f$e_{Q1}\f$ Reactive power error, bus 1 (component base)
        QMAX1,  ///< \f$Q_1^{\max}\f$ Maximum reactive power into bus 1 (component base)
        QMIN1,  ///< \f$Q_1^{\min}\f$ Minimum reactive power into bus 1 (component base)
        QSEL1,  ///< \f$Q_{\mathrm{sel}1}\f$ Limited reactive power reference, bus 1 (component base)
        QCMD1,  ///< \f$Q_{\mathrm{cmd}1}\f$ Reactive power command, bus 1 (component base)
        P2,     ///< \f$P_2\f$ Active power into bus 2 (component base)
        Q2,     ///< \f$Q_2\f$ Reactive power into bus 2 (component base)
        IP2,    ///< \f$I_{p2}\f$ Active current of the capability curve, bus 2 (component base)
        ICIR2,  ///< \f$I_{\mathrm{circ}2}\f$ Reactive current left on the current circle, bus 2 (component base)
        UREF2,  ///< \f$u_{X2}\f$ Reactive control input, bus 2 (component base)
        EQ2,    ///< \f$e_{Q2}\f$ Reactive power error, bus 2 (component base)
        QMAX2,  ///< \f$Q_2^{\max}\f$ Maximum reactive power into bus 2 (component base)
        QMIN2,  ///< \f$Q_2^{\min}\f$ Minimum reactive power into bus 2 (component base)
        QSEL2,  ///< \f$Q_{\mathrm{sel}2}\f$ Limited reactive power reference, bus 2 (component base)
        QCMD2,  ///< \f$Q_{\mathrm{cmd}2}\f$ Reactive power command, bus 2 (component base)
        IR1,    ///< \f$I_{r1}\f$ Real current into bus 1 (system base)
        II1,    ///< \f$I_{i1}\f$ Imaginary current into bus 1 (system base)
        IR2,    ///< \f$I_{r2}\f$ Real current into bus 2 (system base)
        II2,    ///< \f$I_{i2}\f$ Imaginary current into bus 2 (system base)
      };

      /// External variables of a `Vhvdc2`.
      enum class Vhvdc2ExternalVariables : size_t
      {
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active power reference of the inverter on system base
        UDCREF, ///< \f$U_\mathrm{dc}^\mathrm{ref}\f$ DC voltage reference of the rectifier
        VQREF1, ///< \f$X_1^\mathrm{ref}\f$ Reactive control reference of bus 1
        VQREF2, ///< \f$X_2^\mathrm{ref}\f$ Reactive control reference of bus 2
        VR1,
        VI1,
        VR2,
        VI2,
      };

      enum class Vhvdc2CouplingTerms : size_t
      {
        IR1,
        II1,
        IR2,
        II2,
      };

      /**
       * @brief Voltage-source-converter DC line model with separate AC and DC bases.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Vhvdc2 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Vhvdc2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Vhvdc2, Vhvdc2Data>;

        static constexpr auto UCAP   = static_cast<size_t>(Vhvdc2InternalVariables::UCAP);
        static constexpr auto ILINE  = static_cast<size_t>(Vhvdc2InternalVariables::ILINE);
        static constexpr auto XDCV   = static_cast<size_t>(Vhvdc2InternalVariables::XDCV);
        static constexpr auto XDCI   = static_cast<size_t>(Vhvdc2InternalVariables::XDCI);
        static constexpr auto VM1    = static_cast<size_t>(Vhvdc2InternalVariables::VM1);
        static constexpr auto VM2    = static_cast<size_t>(Vhvdc2InternalVariables::VM2);
        static constexpr auto XV1    = static_cast<size_t>(Vhvdc2InternalVariables::XV1);
        static constexpr auto XV2    = static_cast<size_t>(Vhvdc2InternalVariables::XV2);
        static constexpr auto PM1    = static_cast<size_t>(Vhvdc2InternalVariables::PM1);
        static constexpr auto PM2    = static_cast<size_t>(Vhvdc2InternalVariables::PM2);
        static constexpr auto XQ1    = static_cast<size_t>(Vhvdc2InternalVariables::XQ1);
        static constexpr auto XQ2    = static_cast<size_t>(Vhvdc2InternalVariables::XQ2);
        static constexpr auto QM1    = static_cast<size_t>(Vhvdc2InternalVariables::QM1);
        static constexpr auto QM2    = static_cast<size_t>(Vhvdc2InternalVariables::QM2);
        static constexpr auto PRATE  = static_cast<size_t>(Vhvdc2InternalVariables::PRATE);
        static constexpr auto QRATE1 = static_cast<size_t>(Vhvdc2InternalVariables::QRATE1);
        static constexpr auto QRATE2 = static_cast<size_t>(Vhvdc2InternalVariables::QRATE2);
        static constexpr auto VTR1   = static_cast<size_t>(Vhvdc2InternalVariables::VTR1);
        static constexpr auto VTR2   = static_cast<size_t>(Vhvdc2InternalVariables::VTR2);
        static constexpr auto VTI1   = static_cast<size_t>(Vhvdc2InternalVariables::VTI1);
        static constexpr auto VTI2   = static_cast<size_t>(Vhvdc2InternalVariables::VTI2);
        static constexpr auto PCAP   = static_cast<size_t>(Vhvdc2InternalVariables::PCAP);
        static constexpr auto PDCREF = static_cast<size_t>(Vhvdc2InternalVariables::PDCREF);
        static constexpr auto BDC    = static_cast<size_t>(Vhvdc2InternalVariables::BDC);
        static constexpr auto PTR    = static_cast<size_t>(Vhvdc2InternalVariables::PTR);
        static constexpr auto IDCREF = static_cast<size_t>(Vhvdc2InternalVariables::IDCREF);
        static constexpr auto UINV   = static_cast<size_t>(Vhvdc2InternalVariables::UINV);
        static constexpr auto IINV   = static_cast<size_t>(Vhvdc2InternalVariables::IINV);
        static constexpr auto URECT  = static_cast<size_t>(Vhvdc2InternalVariables::URECT);
        static constexpr auto IRECT  = static_cast<size_t>(Vhvdc2InternalVariables::IRECT);
        static constexpr auto P1     = static_cast<size_t>(Vhvdc2InternalVariables::P1);
        static constexpr auto Q1     = static_cast<size_t>(Vhvdc2InternalVariables::Q1);
        static constexpr auto IP1    = static_cast<size_t>(Vhvdc2InternalVariables::IP1);
        static constexpr auto ICIR1  = static_cast<size_t>(Vhvdc2InternalVariables::ICIR1);
        static constexpr auto UREF1  = static_cast<size_t>(Vhvdc2InternalVariables::UREF1);
        static constexpr auto EQ1    = static_cast<size_t>(Vhvdc2InternalVariables::EQ1);
        static constexpr auto QMAX1  = static_cast<size_t>(Vhvdc2InternalVariables::QMAX1);
        static constexpr auto QMIN1  = static_cast<size_t>(Vhvdc2InternalVariables::QMIN1);
        static constexpr auto QSEL1  = static_cast<size_t>(Vhvdc2InternalVariables::QSEL1);
        static constexpr auto QCMD1  = static_cast<size_t>(Vhvdc2InternalVariables::QCMD1);
        static constexpr auto P2     = static_cast<size_t>(Vhvdc2InternalVariables::P2);
        static constexpr auto Q2     = static_cast<size_t>(Vhvdc2InternalVariables::Q2);
        static constexpr auto IP2    = static_cast<size_t>(Vhvdc2InternalVariables::IP2);
        static constexpr auto ICIR2  = static_cast<size_t>(Vhvdc2InternalVariables::ICIR2);
        static constexpr auto UREF2  = static_cast<size_t>(Vhvdc2InternalVariables::UREF2);
        static constexpr auto EQ2    = static_cast<size_t>(Vhvdc2InternalVariables::EQ2);
        static constexpr auto QMAX2  = static_cast<size_t>(Vhvdc2InternalVariables::QMAX2);
        static constexpr auto QMIN2  = static_cast<size_t>(Vhvdc2InternalVariables::QMIN2);
        static constexpr auto QSEL2  = static_cast<size_t>(Vhvdc2InternalVariables::QSEL2);
        static constexpr auto QCMD2  = static_cast<size_t>(Vhvdc2InternalVariables::QCMD2);
        static constexpr auto Y_IR1  = static_cast<size_t>(Vhvdc2InternalVariables::IR1);
        static constexpr auto Y_II1  = static_cast<size_t>(Vhvdc2InternalVariables::II1);
        static constexpr auto Y_IR2  = static_cast<size_t>(Vhvdc2InternalVariables::IR2);
        static constexpr auto Y_II2  = static_cast<size_t>(Vhvdc2InternalVariables::II2);

        static constexpr auto PREF   = static_cast<size_t>(Vhvdc2ExternalVariables::PREF);
        static constexpr auto UDCREF = static_cast<size_t>(Vhvdc2ExternalVariables::UDCREF);
        static constexpr auto VQREF1 = static_cast<size_t>(Vhvdc2ExternalVariables::VQREF1);
        static constexpr auto VQREF2 = static_cast<size_t>(Vhvdc2ExternalVariables::VQREF2);
        static constexpr auto VR1    = static_cast<size_t>(Vhvdc2ExternalVariables::VR1);
        static constexpr auto VI1    = static_cast<size_t>(Vhvdc2ExternalVariables::VI1);
        static constexpr auto VR2    = static_cast<size_t>(Vhvdc2ExternalVariables::VR2);
        static constexpr auto VI2    = static_cast<size_t>(Vhvdc2ExternalVariables::VI2);

        static constexpr auto H_IR1 = static_cast<size_t>(Vhvdc2CouplingTerms::IR1);
        static constexpr auto H_II1 = static_cast<size_t>(Vhvdc2CouplingTerms::II1);
        static constexpr auto H_IR2 = static_cast<size_t>(Vhvdc2CouplingTerms::IR2);
        static constexpr auto H_II2 = static_cast<size_t>(Vhvdc2CouplingTerms::II2);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = VHVDC2_MANIFEST;

        explicit Vhvdc2(const ModelDataT& data);
        ~Vhvdc2() override;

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

        /// Smooth anti-windup derivative between moving limits.
        static __attribute__((always_inline)) inline ScalarT awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

        /// Look up a blocking voltage at the initial DC power.
        RealT blockingVoltage(RealT power, RealT v1, RealT v2, RealT v3, RealT v4) const;

        RealT pref_{ZERO<RealT>};
        RealT udcref_{ZERO<RealT>};
        RealT vqref1_{ZERO<RealT>};
        RealT vqref2_{ZERO<RealT>};
        RealT ir1_{ZERO<RealT>};
        RealT ii1_{ZERO<RealT>};
        RealT ir2_{ZERO<RealT>};
        RealT ii2_{ZERO<RealT>};
        RealT udc_{ZERO<RealT>};
        RealT idc_{ZERO<RealT>};
        RealT ACMVABase_{static_cast<RealT>(1000.0)};
        RealT DCMWRate_{static_cast<RealT>(1000.0)};
        RealT Rdc_{static_cast<RealT>(3.0)};
        RealT L_{ZERO<RealT>};
        RealT C_{ZERO<RealT>};
        RealT Kii_{static_cast<RealT>(0.2)};
        RealT Kpi_{static_cast<RealT>(0.01)};
        RealT Idmax_{static_cast<RealT>(2.0)};
        RealT Idmin_{ZERO<RealT>};
        RealT Kiu_{static_cast<RealT>(400.0)};
        RealT Kpu_{static_cast<RealT>(15.0)};
        RealT Udmax_{static_cast<RealT>(800.0)};
        RealT Udmin_{static_cast<RealT>(100.0)};
        RealT dPmax_{ZERO<RealT>};
        RealT dPmin_{ZERO<RealT>};
        RealT Pmin_{ZERO<RealT>};
        bool  VPFlag_{true};
        RealT Pmax_{static_cast<RealT>(1.1)};
        RealT P1_{static_cast<RealT>(0.2)};
        RealT P2_{static_cast<RealT>(0.5)};
        RealT P3_{static_cast<RealT>(0.8)};
        RealT P4_{ONE<RealT>};
        RealT V1_{static_cast<RealT>(0.2)};
        RealT V2_{static_cast<RealT>(0.5)};
        RealT V3_{static_cast<RealT>(0.8)};
        RealT V4_{static_cast<RealT>(0.9)};
        RealT V5_{static_cast<RealT>(1.2)};
        RealT V6_{static_cast<RealT>(1.3)};
        RealT Tq_{static_cast<RealT>(0.02)};
        RealT Tr_{static_cast<RealT>(0.02)};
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
        bool  DFlag_{true};
        RealT Imax_{static_cast<RealT>(1.2)};
        RealT Ipmax1_{ONE<RealT>};
        RealT Ipmax2_{static_cast<RealT>(0.6)};
        RealT Ipmax3_{static_cast<RealT>(0.3)};
        RealT Iqmax2_{static_cast<RealT>(0.6)};
        RealT Iqmax3_{static_cast<RealT>(0.6)};
        RealT Ipmin1_{ONE<RealT>};
        RealT Ipmin2_{static_cast<RealT>(0.6)};
        RealT Ipmin3_{static_cast<RealT>(0.3)};
        RealT Iqmin2_{static_cast<RealT>(-0.6)};
        RealT Iqmin3_{static_cast<RealT>(-0.6)};
        RealT Pb1_{ZERO<RealT>};
        RealT Pb2_{ZERO<RealT>};
        RealT Pb3_{ZERO<RealT>};
        RealT Pb4_{ZERO<RealT>};
        RealT Vbf1_{ZERO<RealT>};
        RealT Vbf2_{ZERO<RealT>};
        RealT Vbf3_{ZERO<RealT>};
        RealT Vbf4_{ZERO<RealT>};
        RealT Vbt1_{ZERO<RealT>};
        RealT Vbt2_{ZERO<RealT>};
        RealT Vbt3_{ZERO<RealT>};
        RealT Vbt4_{ZERO<RealT>};
        RealT Vunblk_{ZERO<RealT>};
        RealT plldelay_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT ibase_{ZERO<RealT>};
        RealT l_on_{ZERO<RealT>};
        RealT c_on_{ZERO<RealT>};
        RealT rline_{ZERO<RealT>};
        RealT wl_{ZERO<RealT>};
        RealT wc_{ZERO<RealT>};
        RealT kiv_dc_{ZERO<RealT>};
        RealT kpv_dc_{ZERO<RealT>};
        RealT kic_dc_{ZERO<RealT>};
        RealT kpc_dc_{ZERO<RealT>};
        RealT ilo_{ZERO<RealT>};
        RealT ihi_{ZERO<RealT>};
        RealT ulo_{ZERO<RealT>};
        RealT uhi_{ZERO<RealT>};
        RealT adc_{ZERO<RealT>};
        RealT adiv_{ZERO<RealT>};
        RealT kdc_{ZERO<RealT>};
        RealT tvolt_{ZERO<RealT>};
        RealT tdly_{ZERO<RealT>};
        RealT rp_on_{ZERO<RealT>};
        RealT rq_on_{ZERO<RealT>};
        RealT rq0_{ZERO<RealT>};
        RealT iqmax1_{ZERO<RealT>};
        RealT iqmax2_{ZERO<RealT>};
        RealT iqmax3_{ZERO<RealT>};
        RealT iqmin1_{ZERO<RealT>};
        RealT iqmin2_{ZERO<RealT>};
        RealT iqmin3_{ZERO<RealT>};
        RealT kqmax1_{ZERO<RealT>};
        RealT kqmax2_{ZERO<RealT>};
        RealT kqmin1_{ZERO<RealT>};
        RealT kqmin2_{ZERO<RealT>};
        RealT slope1_{ZERO<RealT>};
        RealT slope2_{ZERO<RealT>};
        RealT slope3_{ZERO<RealT>};
        RealT slope4_{ZERO<RealT>};
        RealT slope5_{ZERO<RealT>};
        RealT v_on_{ZERO<RealT>};
        RealT kref_{ZERO<RealT>};
        RealT kiref_{ZERO<RealT>};
        RealT vblkf_{ZERO<RealT>};
        RealT b1_on_{ZERO<RealT>};
        RealT vblkt_{ZERO<RealT>};
        RealT b2_on_{ZERO<RealT>};
        RealT pf1_on_{ZERO<RealT>};
        RealT pf2_on_{ZERO<RealT>};
        RealT kq1_{ZERO<RealT>};
        RealT kq2_{ZERO<RealT>};
        RealT d_on_{ZERO<RealT>};
        RealT vp_on_{ZERO<RealT>};
        RealT rect1_{ZERO<RealT>};
        RealT effrect_{ZERO<RealT>};
        RealT effinv_{ZERO<RealT>};

        BusPortsT bus_ports_;

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
