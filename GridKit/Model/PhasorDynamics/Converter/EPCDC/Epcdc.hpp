/**
 * @file Epcdc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EPCDC converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/EPCDC/EpcdcData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Epcdc`.
      enum class EpcdcInternalVariables : size_t
      {
        UMI,  ///< \f$u_{MI}\f$ Measured DC voltage, inverter
        UMR,  ///< \f$u_{MR}\f$ Measured DC voltage, rectifier
        ULI,  ///< \f$u_{LI}\f$ DC voltage of the current limit, inverter
        ULR,  ///< \f$u_{LR}\f$ DC voltage of the current limit, rectifier
        VM2,  ///< \f$V_{M2}\f$ Filtered voltage of bus 2
        ILI,  ///< \f$i_{LI}\f$ Current limit, inverter
        ILR,  ///< \f$i_{LR}\f$ Current limit, rectifier
        IDC,  ///< \f$i_\mathrm{dc}\f$ DC current
        UL,   ///< \f$u_L\f$ DC voltage set by the inverter
        UR,   ///< \f$u_R\f$ DC voltage of the rectifier
        S1,   ///< \f$s_1\f$ Instantaneous block
        S2,   ///< \f$s_2\f$ Delayed block
        S3,   ///< \f$s_3\f$ Instantaneous bypass
        S4,   ///< \f$s_4\f$ Delayed bypass
        S5,   ///< \f$s_5\f$ Forced current control
        X1,   ///< \f$x_1\f$ Normalized timer 1
        X2,   ///< \f$x_2\f$ Normalized timer 2
        X3,   ///< \f$x_3\f$ Normalized timer 3
        X4,   ///< \f$x_4\f$ Normalized timer 4
        X5,   ///< \f$x_5\f$ Normalized timer 5
        X6,   ///< \f$x_6\f$ Normalized timer 6
        X7,   ///< \f$x_7\f$ Normalized timer 7
        ISET, ///< \f$i_\mathrm{set}\f$ DC current setpoint
      };

      /// External variables of a `Epcdc`.
      enum class EpcdcExternalVariables : size_t
      {
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active power reference on system base
        PAUX,   ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
        UDCREF, ///< \f$U_\mathrm{dc}^\mathrm{ref}\f$ DC voltage reference
        VR1,    ///< \f$V_{r1}\f$ Voltage of bus 1, real component
        VI1,    ///< \f$V_{i1}\f$ Voltage of bus 1, imaginary component
        VR2,    ///< \f$V_{r2}\f$ Voltage of bus 2, real component
        VI2,    ///< \f$V_{i2}\f$ Voltage of bus 2, imaginary component
      };

      /// Coupling terms of a `Epcdc`.
      enum class EpcdcCouplingTerms : size_t
      {
        IR1, ///< \f$I_{r1}\f$ Current into the bus, real component, bus 1 (system base)
        II1, ///< \f$I_{i1}\f$ Current into the bus, imaginary component, bus 1 (system base)
        IR2, ///< \f$I_{r2}\f$ Current into the bus, real component, bus 2 (system base)
        II2, ///< \f$I_{i2}\f$ Current into the bus, imaginary component, bus 2 (system base)
      };

      /**
       * @brief EPCDC is a DC line between two line-commutated converters without firing angle dynamics.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Epcdc : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename EpcdcData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Epcdc, EpcdcData>;

        static constexpr auto UMI  = static_cast<size_t>(EpcdcInternalVariables::UMI);
        static constexpr auto UMR  = static_cast<size_t>(EpcdcInternalVariables::UMR);
        static constexpr auto ULI  = static_cast<size_t>(EpcdcInternalVariables::ULI);
        static constexpr auto ULR  = static_cast<size_t>(EpcdcInternalVariables::ULR);
        static constexpr auto VM2  = static_cast<size_t>(EpcdcInternalVariables::VM2);
        static constexpr auto ILI  = static_cast<size_t>(EpcdcInternalVariables::ILI);
        static constexpr auto ILR  = static_cast<size_t>(EpcdcInternalVariables::ILR);
        static constexpr auto IDC  = static_cast<size_t>(EpcdcInternalVariables::IDC);
        static constexpr auto UL   = static_cast<size_t>(EpcdcInternalVariables::UL);
        static constexpr auto UR   = static_cast<size_t>(EpcdcInternalVariables::UR);
        static constexpr auto S1   = static_cast<size_t>(EpcdcInternalVariables::S1);
        static constexpr auto S2   = static_cast<size_t>(EpcdcInternalVariables::S2);
        static constexpr auto S3   = static_cast<size_t>(EpcdcInternalVariables::S3);
        static constexpr auto S4   = static_cast<size_t>(EpcdcInternalVariables::S4);
        static constexpr auto S5   = static_cast<size_t>(EpcdcInternalVariables::S5);
        static constexpr auto X1   = static_cast<size_t>(EpcdcInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(EpcdcInternalVariables::X2);
        static constexpr auto X3   = static_cast<size_t>(EpcdcInternalVariables::X3);
        static constexpr auto X4   = static_cast<size_t>(EpcdcInternalVariables::X4);
        static constexpr auto X5   = static_cast<size_t>(EpcdcInternalVariables::X5);
        static constexpr auto X6   = static_cast<size_t>(EpcdcInternalVariables::X6);
        static constexpr auto X7   = static_cast<size_t>(EpcdcInternalVariables::X7);
        static constexpr auto ISET = static_cast<size_t>(EpcdcInternalVariables::ISET);

        static constexpr auto PREF   = static_cast<size_t>(EpcdcExternalVariables::PREF);
        static constexpr auto PAUX   = static_cast<size_t>(EpcdcExternalVariables::PAUX);
        static constexpr auto UDCREF = static_cast<size_t>(EpcdcExternalVariables::UDCREF);
        static constexpr auto VR1    = static_cast<size_t>(EpcdcExternalVariables::VR1);
        static constexpr auto VI1    = static_cast<size_t>(EpcdcExternalVariables::VI1);
        static constexpr auto VR2    = static_cast<size_t>(EpcdcExternalVariables::VR2);
        static constexpr auto VI2    = static_cast<size_t>(EpcdcExternalVariables::VI2);

        static constexpr auto IR1 = static_cast<size_t>(EpcdcCouplingTerms::IR1);
        static constexpr auto II1 = static_cast<size_t>(EpcdcCouplingTerms::II1);
        static constexpr auto IR2 = static_cast<size_t>(EpcdcCouplingTerms::IR2);
        static constexpr auto II2 = static_cast<size_t>(EpcdcCouplingTerms::II2);

        static constexpr IdxT  POWER_CONTROL   = 1;
        static constexpr IdxT  CURRENT_CONTROL = 2;
        static constexpr RealT VMIN            = static_cast<RealT>(0.05);
        static constexpr RealT UMIN            = static_cast<RealT>(0.05);
        static constexpr RealT COS_MAX         = static_cast<RealT>(0.999);
        static constexpr RealT RIGHT_ANGLE     = static_cast<RealT>(90.0);
        static constexpr RealT HALF_TURN       = static_cast<RealT>(180.0);

      public:
        static constexpr const auto& manifest = EPCDC_MANIFEST;

        explicit Epcdc(const ModelDataT& data);
        ~Epcdc() override;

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

        static __attribute__((always_inline)) inline ScalarT terminalVoltage(ScalarT vr, ScalarT vi);
        static __attribute__((always_inline)) inline ScalarT dip(ScalarT e, RealT threshold);
        static __attribute__((always_inline)) inline ScalarT powerFactor(ScalarT cosine, ScalarT drop);
        static __attribute__((always_inline)) inline ScalarT timerRate(ScalarT x, ScalarT q, RealT duration);
        static __attribute__((always_inline)) inline ScalarT voltageLag(ScalarT u, ScalarT um, RealT rising, RealT falling);

        __attribute__((always_inline)) inline ScalarT blocking(const ScalarT* y) const;
        __attribute__((always_inline)) inline ScalarT bypassing(const ScalarT* y) const;

        RealT ir1_{ZERO<RealT>};
        RealT ii1_{ZERO<RealT>};
        RealT ir2_{ZERO<RealT>};
        RealT ii2_{ZERO<RealT>};
        RealT udc_{ZERO<RealT>};
        RealT idc_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT udcref_{ZERO<RealT>};
        IdxT  ControlMode_{1};
        bool  PowerSpecifiedAtRectifier_{true};
        RealT VCMODE_{static_cast<RealT>(400.0)};
        IdxT  Nrect_{2};
        IdxT  Ninv_{2};
        RealT Xcr_{static_cast<RealT>(13.0)};
        RealT Xci_{static_cast<RealT>(13.0)};
        RealT Rcr_{ZERO<RealT>};
        RealT Rci_{ZERO<RealT>};
        RealT Dbaser_{static_cast<RealT>(213.0)};
        RealT Dbasei_{static_cast<RealT>(209.0)};
        RealT Tapr_{ONE<RealT>};
        RealT Tapi_{ONE<RealT>};
        RealT Vdioder_{ZERO<RealT>};
        RealT Vdiodei_{ZERO<RealT>};
        RealT Rdc_{static_cast<RealT>(5.0)};
        RealT Rcomp_{ZERO<RealT>};
        RealT alphamin_{static_cast<RealT>(5.0)};
        RealT gammamin_{static_cast<RealT>(15.0)};
        RealT tmeasv_{static_cast<RealT>(0.02)};
        RealT trdown_{static_cast<RealT>(0.02)};
        RealT trup_{static_cast<RealT>(0.2)};
        RealT tidown_{static_cast<RealT>(0.02)};
        RealT tiup_{static_cast<RealT>(0.2)};
        RealT v1r_{static_cast<RealT>(150.0)};
        RealT v2r_{static_cast<RealT>(300.0)};
        RealT v3r_{static_cast<RealT>(200.0)};
        RealT v4r_{static_cast<RealT>(350.0)};
        RealT c1r_{static_cast<RealT>(0.3)};
        RealT c2r_{static_cast<RealT>(1.2)};
        RealT v1i_{static_cast<RealT>(150.0)};
        RealT v2i_{static_cast<RealT>(300.0)};
        RealT v3i_{static_cast<RealT>(200.0)};
        RealT v4i_{static_cast<RealT>(350.0)};
        RealT c1i_{static_cast<RealT>(0.3)};
        RealT c2i_{static_cast<RealT>(1.2)};
        RealT cmin_{static_cast<RealT>(100.0)};
        RealT cmax_{static_cast<RealT>(2400.0)};
        RealT vblock_{static_cast<RealT>(0.5)};
        RealT vunbl_{static_cast<RealT>(0.65)};
        RealT tblock_{static_cast<RealT>(0.1)};
        RealT vbypas_{static_cast<RealT>(0.5)};
        RealT vunby_{static_cast<RealT>(0.65)};
        RealT tbypas_{static_cast<RealT>(0.1)};
        RealT tcmode_{static_cast<RealT>(0.1)};
        RealT vdeblk_{static_cast<RealT>(0.6)};
        RealT tdeblk_{static_cast<RealT>(0.1)};
        RealT treblk_{static_cast<RealT>(0.1)};
        RealT vacbyp_{static_cast<RealT>(0.6)};
        RealT tdebyp_{static_cast<RealT>(0.1)};
        RealT tinbyp_{static_cast<RealT>(0.1)};
        RealT vchange_{static_cast<RealT>(0.3)};
        RealT tvchange_{static_cast<RealT>(0.05)};
        RealT imarg_{static_cast<RealT>(200.0)};

        /// Derived from the parameters and the initial operating point
        RealT kr_{ZERO<RealT>};
        RealT ki_{ZERO<RealT>};
        RealT xr_{ZERO<RealT>};
        RealT xi_{ZERO<RealT>};
        RealT rr_{ZERO<RealT>};
        RealT ri_{ZERO<RealT>};
        RealT udr_{ZERO<RealT>};
        RealT udi_{ZERO<RealT>};
        RealT rdc_{ZERO<RealT>};
        RealT rcomp_{ZERO<RealT>};
        RealT ucm_{ZERO<RealT>};
        RealT u1r_{ZERO<RealT>};
        RealT u2r_{ZERO<RealT>};
        RealT u3r_{ZERO<RealT>};
        RealT u4r_{ZERO<RealT>};
        RealT u1i_{ZERO<RealT>};
        RealT u2i_{ZERO<RealT>};
        RealT u3i_{ZERO<RealT>};
        RealT u4i_{ZERO<RealT>};
        RealT imin_{ZERO<RealT>};
        RealT imax_{ZERO<RealT>};
        RealT delta_{ZERO<RealT>};
        RealT s_p_{ZERO<RealT>};
        RealT s_i_{ZERO<RealT>};
        RealT m_k1_{ZERO<RealT>};
        RealT m_k2_{ZERO<RealT>};
        RealT m_kr_{ZERO<RealT>};
        RealT m_b1_{ZERO<RealT>};
        RealT m_b2_{ZERO<RealT>};
        RealT m_br_{ZERO<RealT>};
        RealT m_b3_{ZERO<RealT>};
        RealT cos_alpha_{ZERO<RealT>};
        RealT cos_gamma_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
