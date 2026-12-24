/**
 * @file Vscdct.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the VSCDCT VSC DC line model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VSCDCT/VscdctData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Vscdct`.
      enum class VscdctInternalVariables : size_t
      {
        PDES1,  ///< \f$P_{d1}\f$ Desired active power into bus 1
        XQ1,    ///< \f$x_{Q1}\f$ Reactive control integrator, bus 1
        VM1,    ///< \f$V_{f1}\f$ Filtered voltage of bus 1
        PDES2,  ///< \f$P_{d2}\f$ Desired active power into bus 2
        XQ2,    ///< \f$x_{Q2}\f$ Reactive control integrator, bus 2
        VM2,    ///< \f$V_{f2}\f$ Filtered voltage of bus 2
        VTR1,   ///< \f$V_{Tr1}\f$ Real part of the voltage that converts the power of end 1
        VTR2,   ///< \f$V_{Tr2}\f$ Real part of the voltage that converts the power of end 2
        VTI1,   ///< \f$V_{Ti1}\f$ Imaginary part of the voltage that converts the power of end 1
        VTI2,   ///< \f$V_{Ti2}\f$ Imaginary part of the voltage that converts the power of end 2
        PDCORD, ///< \f$P_\mathrm{ord}\f$ Power order at the power-controlling end (component base)
        PDCLIM, ///< \f$P_\mathrm{lim}\f$ Power limit at the power-controlling end (component base)
        PLIN,   ///< \f$P_\mathrm{in}\f$ Input of the power limit (component base)
        IDC,    ///< \f$I_\mathrm{dc}\f$ DC current from bus 1 to bus 2
        PV,     ///< \f$P_v\f$ Power setpoint of the voltage-controlling end (component base)
        ILT,    ///< \f$I_\mathrm{t}\f$ DC current of the translated power limit
        PLT,    ///< \f$P_\mathrm{t}\f$ Power limit of the voltage-controlling end translated to the other end (component base)
        Q1,     ///< \f$Q_1\f$ Reactive power into bus 1
        UQ1,    ///< \f$u_{Q1}\f$ Proportional part of the reactive control, bus 1
        IPD1,   ///< \f$I_{pd1}\f$ Desired active current, bus 1
        IQD1,   ///< \f$I_{qd1}\f$ Desired reactive current, bus 1
        ICIR1,  ///< \f$I_{\mathrm{circ}1}\f$ Current left beside the current with priority, bus 1
        LAM1,   ///< \f$\lambda_1\f$ Relative change by the shared reduction, bus 1
        IPO1,   ///< \f$I_{p1}\f$ Limited active current, bus 1
        IQO1,   ///< \f$I_{q1}\f$ Limited reactive current, bus 1
        IQX1,   ///< \f$I_{q1}^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage limit, bus 1
        Q2,     ///< \f$Q_2\f$ Reactive power into bus 2
        UQ2,    ///< \f$u_{Q2}\f$ Proportional part of the reactive control, bus 2
        IPD2,   ///< \f$I_{pd2}\f$ Desired active current, bus 2
        IQD2,   ///< \f$I_{qd2}\f$ Desired reactive current, bus 2
        ICIR2,  ///< \f$I_{\mathrm{circ}2}\f$ Current left beside the current with priority, bus 2
        LAM2,   ///< \f$\lambda_2\f$ Relative change by the shared reduction, bus 2
        IPO2,   ///< \f$I_{p2}\f$ Limited active current, bus 2
        IQO2,   ///< \f$I_{q2}\f$ Limited reactive current, bus 2
        IQX2,   ///< \f$I_{q2}^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage limit, bus 2
        IR1,    ///< \f$I_{r1}\f$ Real current into bus 1 (system base)
        II1,    ///< \f$I_{i1}\f$ Imaginary current into bus 1 (system base)
        IR2,    ///< \f$I_{r2}\f$ Real current into bus 2 (system base)
        II2,    ///< \f$I_{i2}\f$ Imaginary current into bus 2 (system base)
      };

      /// External variables of a `Vscdct`.
      enum class VscdctExternalVariables : size_t
      {
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active power reference of the power-controlling end on system base
        VQREF1, ///< \f$X_1^\mathrm{ref}\f$ Reactive control reference of bus 1
        VQREF2, ///< \f$X_2^\mathrm{ref}\f$ Reactive control reference of bus 2
        VR1,
        VI1,
        VR2,
        VI2,
      };

      enum class VscdctCouplingTerms : size_t
      {
        IR1,
        II1,
        IR2,
        II2,
      };

      /**
       * @brief Voltage-source-converter DC line model with an algebraic DC line.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Vscdct : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename VscdctData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Vscdct, VscdctData>;

        static constexpr auto PDES1  = static_cast<size_t>(VscdctInternalVariables::PDES1);
        static constexpr auto XQ1    = static_cast<size_t>(VscdctInternalVariables::XQ1);
        static constexpr auto VM1    = static_cast<size_t>(VscdctInternalVariables::VM1);
        static constexpr auto PDES2  = static_cast<size_t>(VscdctInternalVariables::PDES2);
        static constexpr auto XQ2    = static_cast<size_t>(VscdctInternalVariables::XQ2);
        static constexpr auto VM2    = static_cast<size_t>(VscdctInternalVariables::VM2);
        static constexpr auto VTR1   = static_cast<size_t>(VscdctInternalVariables::VTR1);
        static constexpr auto VTR2   = static_cast<size_t>(VscdctInternalVariables::VTR2);
        static constexpr auto VTI1   = static_cast<size_t>(VscdctInternalVariables::VTI1);
        static constexpr auto VTI2   = static_cast<size_t>(VscdctInternalVariables::VTI2);
        static constexpr auto PDCORD = static_cast<size_t>(VscdctInternalVariables::PDCORD);
        static constexpr auto PDCLIM = static_cast<size_t>(VscdctInternalVariables::PDCLIM);
        static constexpr auto PLIN   = static_cast<size_t>(VscdctInternalVariables::PLIN);
        static constexpr auto IDC    = static_cast<size_t>(VscdctInternalVariables::IDC);
        static constexpr auto PV     = static_cast<size_t>(VscdctInternalVariables::PV);
        static constexpr auto ILT    = static_cast<size_t>(VscdctInternalVariables::ILT);
        static constexpr auto PLT    = static_cast<size_t>(VscdctInternalVariables::PLT);
        static constexpr auto Q1     = static_cast<size_t>(VscdctInternalVariables::Q1);
        static constexpr auto UQ1    = static_cast<size_t>(VscdctInternalVariables::UQ1);
        static constexpr auto IPD1   = static_cast<size_t>(VscdctInternalVariables::IPD1);
        static constexpr auto IQD1   = static_cast<size_t>(VscdctInternalVariables::IQD1);
        static constexpr auto ICIR1  = static_cast<size_t>(VscdctInternalVariables::ICIR1);
        static constexpr auto LAM1   = static_cast<size_t>(VscdctInternalVariables::LAM1);
        static constexpr auto IPO1   = static_cast<size_t>(VscdctInternalVariables::IPO1);
        static constexpr auto IQO1   = static_cast<size_t>(VscdctInternalVariables::IQO1);
        static constexpr auto IQX1   = static_cast<size_t>(VscdctInternalVariables::IQX1);
        static constexpr auto Q2     = static_cast<size_t>(VscdctInternalVariables::Q2);
        static constexpr auto UQ2    = static_cast<size_t>(VscdctInternalVariables::UQ2);
        static constexpr auto IPD2   = static_cast<size_t>(VscdctInternalVariables::IPD2);
        static constexpr auto IQD2   = static_cast<size_t>(VscdctInternalVariables::IQD2);
        static constexpr auto ICIR2  = static_cast<size_t>(VscdctInternalVariables::ICIR2);
        static constexpr auto LAM2   = static_cast<size_t>(VscdctInternalVariables::LAM2);
        static constexpr auto IPO2   = static_cast<size_t>(VscdctInternalVariables::IPO2);
        static constexpr auto IQO2   = static_cast<size_t>(VscdctInternalVariables::IQO2);
        static constexpr auto IQX2   = static_cast<size_t>(VscdctInternalVariables::IQX2);
        static constexpr auto Y_IR1  = static_cast<size_t>(VscdctInternalVariables::IR1);
        static constexpr auto Y_II1  = static_cast<size_t>(VscdctInternalVariables::II1);
        static constexpr auto Y_IR2  = static_cast<size_t>(VscdctInternalVariables::IR2);
        static constexpr auto Y_II2  = static_cast<size_t>(VscdctInternalVariables::II2);

        static constexpr auto PREF   = static_cast<size_t>(VscdctExternalVariables::PREF);
        static constexpr auto VQREF1 = static_cast<size_t>(VscdctExternalVariables::VQREF1);
        static constexpr auto VQREF2 = static_cast<size_t>(VscdctExternalVariables::VQREF2);
        static constexpr auto VR1    = static_cast<size_t>(VscdctExternalVariables::VR1);
        static constexpr auto VI1    = static_cast<size_t>(VscdctExternalVariables::VI1);
        static constexpr auto VR2    = static_cast<size_t>(VscdctExternalVariables::VR2);
        static constexpr auto VI2    = static_cast<size_t>(VscdctExternalVariables::VI2);

        static constexpr auto H_IR1 = static_cast<size_t>(VscdctCouplingTerms::IR1);
        static constexpr auto H_II1 = static_cast<size_t>(VscdctCouplingTerms::II1);
        static constexpr auto H_IR2 = static_cast<size_t>(VscdctCouplingTerms::IR2);
        static constexpr auto H_II2 = static_cast<size_t>(VscdctCouplingTerms::II2);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = VSCDCT_MANIFEST;

        explicit Vscdct(const ModelDataT& data);
        ~Vscdct() override;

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

        /// Loss of a converter in MW.
        static __attribute__((always_inline)) inline ScalarT converterLoss(ScalarT current, RealT fixed, RealT slope, RealT minimum, RealT on);

        RealT idc_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT vqref1_{ZERO<RealT>};
        RealT vqref2_{ZERO<RealT>};
        RealT ir1_{ZERO<RealT>};
        RealT ii1_{ZERO<RealT>};
        RealT ir2_{ZERO<RealT>};
        RealT ii2_{ZERO<RealT>};
        RealT SMAXFROM_{static_cast<RealT>(1000.0)};
        RealT SMAXTO_{static_cast<RealT>(1000.0)};
        RealT PWFFROM_{static_cast<RealT>(0.5)};
        RealT PWFTO_{static_cast<RealT>(0.5)};
        bool  ACMODEFROM_{true};
        bool  ACMODETO_{true};
        bool  DCMODEFROM_{false};
        bool  DCMODETO_{true};
        RealT RDC_{ONE<RealT>};
        RealT FromVDCSet_{static_cast<RealT>(400.0)};
        RealT ToVDCSet_{static_cast<RealT>(400.0)};
        RealT FromMinLoss_{ZERO<RealT>};
        RealT FromALoss_{static_cast<RealT>(1000.0)};
        RealT FromBLoss_{static_cast<RealT>(2.0)};
        RealT ToMinLoss_{ZERO<RealT>};
        RealT ToALoss_{static_cast<RealT>(1000.0)};
        RealT ToBLoss_{static_cast<RealT>(2.0)};
        RealT Tpo1_{static_cast<RealT>(0.05)};
        RealT Tacm1_{static_cast<RealT>(0.02)};
        RealT Kp1_{ONE<RealT>};
        RealT Tac1_{static_cast<RealT>(0.1)};
        RealT Droop1_{ZERO<RealT>};
        RealT Kt1_{ONE<RealT>};
        RealT Ktp1_{ONE<RealT>};
        RealT VCLimit1_{ZERO<RealT>};
        RealT Qmax1_{static_cast<RealT>(500.0)};
        RealT Qmin1_{static_cast<RealT>(-500.0)};
        RealT Iacmax1_{static_cast<RealT>(1.2)};
        RealT Xreact1_{static_cast<RealT>(0.1)};
        RealT Vcmx1_{static_cast<RealT>(1.2)};
        RealT Tpo2_{static_cast<RealT>(0.05)};
        RealT Tacm2_{static_cast<RealT>(0.02)};
        RealT Kp2_{ONE<RealT>};
        RealT Tac2_{static_cast<RealT>(0.1)};
        RealT Droop2_{ZERO<RealT>};
        RealT Kt2_{ONE<RealT>};
        RealT Ktp2_{ONE<RealT>};
        RealT VCLimit2_{ZERO<RealT>};
        RealT Qmax2_{static_cast<RealT>(500.0)};
        RealT Qmin2_{static_cast<RealT>(-500.0)};
        RealT Iacmax2_{static_cast<RealT>(1.2)};
        RealT Xreact2_{static_cast<RealT>(0.1)};
        RealT Vcmx2_{static_cast<RealT>(1.2)};
        RealT TpoDCL_{static_cast<RealT>(0.05)};
        RealT Tpolim_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT ks_{ZERO<RealT>};
        RealT from_on_{ZERO<RealT>};
        RealT dir_{ZERO<RealT>};
        RealT vset_{ZERO<RealT>};
        RealT vmw_{ZERO<RealT>};
        RealT rmw_{ZERO<RealT>};
        RealT ac1_on_{ZERO<RealT>};
        RealT min1_on_{ZERO<RealT>};
        RealT q1_on_{ZERO<RealT>};
        RealT p1_on_{ZERO<RealT>};
        RealT mix1_{ZERO<RealT>};
        RealT qlo1_{ZERO<RealT>};
        RealT qhi1_{ZERO<RealT>};
        RealT ac2_on_{ZERO<RealT>};
        RealT min2_on_{ZERO<RealT>};
        RealT q2_on_{ZERO<RealT>};
        RealT p2_on_{ZERO<RealT>};
        RealT mix2_{ZERO<RealT>};
        RealT qlo2_{ZERO<RealT>};
        RealT qhi2_{ZERO<RealT>};
        RealT tvolt_{ZERO<RealT>};
        RealT dpv_{ZERO<RealT>};

        BusPortsT bus_ports_;

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
