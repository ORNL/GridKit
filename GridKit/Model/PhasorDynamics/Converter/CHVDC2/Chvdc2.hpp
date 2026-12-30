/**
 * @file Chvdc2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CHVDC2 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <numbers>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHVDC2/Chvdc2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Chvdc2`.
      enum class Chvdc2InternalVariables : size_t
      {
        IMR,    ///< \f$i_{MR}\f$ Measured current, rectifier
        UMR,    ///< \f$u_{MR}\f$ Measured DC voltage, rectifier
        VM1,    ///< \f$V_{M1}\f$ Filtered voltage of bus 1
        IMI,    ///< \f$i_{MI}\f$ Measured current, inverter
        UMI,    ///< \f$u_{MI}\f$ Measured DC voltage, inverter
        VM2,    ///< \f$V_{M2}\f$ Filtered voltage of bus 2
        XR,     ///< \f$x_R\f$ Current control integrator, rectifier
        ALPHAR, ///< \f$\alpha_R\f$ Firing angle of the rectifier
        XW,     ///< \f$x_W\f$ Washout state of the minimum angle limiter
        IAR,    ///< \f$i_{AR}\f$ AC voltage-dependent limit, rectifier
        XI,     ///< \f$x_I\f$ Current control integrator, inverter
        ALPHAI, ///< \f$\alpha_I\f$ Firing angle of the inverter
        XF,     ///< \f$x_F\f$ Current order signal of the maximum angle
        XE,     ///< \f$x_E\f$ Current error signal of the maximum angle
        IAI,    ///< \f$i_{AI}\f$ AC voltage-dependent limit, inverter
        IDCR,   ///< \f$i_R\f$ DC current of the rectifier
        IDCI,   ///< \f$i_I\f$ DC current of the inverter
        UC,     ///< \f$u_C\f$ Voltage of the DC capacitance
        XA,     ///< \f$x_A\f$ Normalized timer of the minimum angle limiter
        SA,     ///< \f$s_A\f$ Minimum angle limiter active
        XB,     ///< \f$x_B\f$ Normalized timer of the commutation failure
        SB,     ///< \f$s_B\f$ Commutation failure active
        SF,     ///< \f$s_F\f$ Extinction angle not yet recovered
      };

      /// External variables of a `Chvdc2`.
      enum class Chvdc2ExternalVariables : size_t
      {
        IDCREF, ///< \f$I_\mathrm{dc}^\mathrm{ref}\f$ DC current reference
        IAUX,   ///< \f$I_\mathrm{dc}^\mathrm{aux}\f$ Auxiliary current signal
        COSREF, ///< \f$c^\mathrm{ref}\f$ Reference of the maximum angle of the inverter
        VR1,    ///< \f$V_{r1}\f$ Voltage of bus 1, real component
        VI1,    ///< \f$V_{i1}\f$ Voltage of bus 1, imaginary component
        VR2,    ///< \f$V_{r2}\f$ Voltage of bus 2, real component
        VI2,    ///< \f$V_{i2}\f$ Voltage of bus 2, imaginary component
      };

      /// Coupling terms of a `Chvdc2`.
      enum class Chvdc2CouplingTerms : size_t
      {
        IR1, ///< \f$I_{r1}\f$ Current into the bus, real component, bus 1 (system base)
        II1, ///< \f$I_{i1}\f$ Current into the bus, imaginary component, bus 1 (system base)
        IR2, ///< \f$I_{r2}\f$ Current into the bus, real component, bus 2 (system base)
        II2, ///< \f$I_{i2}\f$ Current into the bus, imaginary component, bus 2 (system base)
      };

      /**
       * @brief CHVDC2 is a generic model of a DC line between two line-commutated converters.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Chvdc2 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::in_service_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Chvdc2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Chvdc2, Chvdc2Data>;

        static constexpr auto IMR    = static_cast<size_t>(Chvdc2InternalVariables::IMR);
        static constexpr auto UMR    = static_cast<size_t>(Chvdc2InternalVariables::UMR);
        static constexpr auto VM1    = static_cast<size_t>(Chvdc2InternalVariables::VM1);
        static constexpr auto IMI    = static_cast<size_t>(Chvdc2InternalVariables::IMI);
        static constexpr auto UMI    = static_cast<size_t>(Chvdc2InternalVariables::UMI);
        static constexpr auto VM2    = static_cast<size_t>(Chvdc2InternalVariables::VM2);
        static constexpr auto XR     = static_cast<size_t>(Chvdc2InternalVariables::XR);
        static constexpr auto ALPHAR = static_cast<size_t>(Chvdc2InternalVariables::ALPHAR);
        static constexpr auto XW     = static_cast<size_t>(Chvdc2InternalVariables::XW);
        static constexpr auto IAR    = static_cast<size_t>(Chvdc2InternalVariables::IAR);
        static constexpr auto XI     = static_cast<size_t>(Chvdc2InternalVariables::XI);
        static constexpr auto ALPHAI = static_cast<size_t>(Chvdc2InternalVariables::ALPHAI);
        static constexpr auto XF     = static_cast<size_t>(Chvdc2InternalVariables::XF);
        static constexpr auto XE     = static_cast<size_t>(Chvdc2InternalVariables::XE);
        static constexpr auto IAI    = static_cast<size_t>(Chvdc2InternalVariables::IAI);
        static constexpr auto IDCR   = static_cast<size_t>(Chvdc2InternalVariables::IDCR);
        static constexpr auto IDCI   = static_cast<size_t>(Chvdc2InternalVariables::IDCI);
        static constexpr auto UC     = static_cast<size_t>(Chvdc2InternalVariables::UC);
        static constexpr auto XA     = static_cast<size_t>(Chvdc2InternalVariables::XA);
        static constexpr auto SA     = static_cast<size_t>(Chvdc2InternalVariables::SA);
        static constexpr auto XB     = static_cast<size_t>(Chvdc2InternalVariables::XB);
        static constexpr auto SB     = static_cast<size_t>(Chvdc2InternalVariables::SB);
        static constexpr auto SF     = static_cast<size_t>(Chvdc2InternalVariables::SF);

        static constexpr auto IDCREF = static_cast<size_t>(Chvdc2ExternalVariables::IDCREF);
        static constexpr auto IAUX   = static_cast<size_t>(Chvdc2ExternalVariables::IAUX);
        static constexpr auto COSREF = static_cast<size_t>(Chvdc2ExternalVariables::COSREF);
        static constexpr auto VR1    = static_cast<size_t>(Chvdc2ExternalVariables::VR1);
        static constexpr auto VI1    = static_cast<size_t>(Chvdc2ExternalVariables::VI1);
        static constexpr auto VR2    = static_cast<size_t>(Chvdc2ExternalVariables::VR2);
        static constexpr auto VI2    = static_cast<size_t>(Chvdc2ExternalVariables::VI2);

        static constexpr auto IR1 = static_cast<size_t>(Chvdc2CouplingTerms::IR1);
        static constexpr auto II1 = static_cast<size_t>(Chvdc2CouplingTerms::II1);
        static constexpr auto IR2 = static_cast<size_t>(Chvdc2CouplingTerms::IR2);
        static constexpr auto II2 = static_cast<size_t>(Chvdc2CouplingTerms::II2);

        static constexpr RealT VMIN        = static_cast<RealT>(0.05);
        static constexpr RealT COS_MAX     = static_cast<RealT>(0.999);
        static constexpr RealT DIVISOR_MIN = static_cast<RealT>(0.05);
        static constexpr RealT FAILED      = static_cast<RealT>(0.9);
        static constexpr RealT HALF_TURN   = static_cast<RealT>(180.0);
        static constexpr RealT DEGREES     = HALF_TURN / std::numbers::pi_v<RealT>;

      public:
        static constexpr const auto& manifest = CHVDC2_MANIFEST;

        explicit Chvdc2(const ModelDataT& data);
        ~Chvdc2() override;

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
        static __attribute__((always_inline)) inline ScalarT voltageLag(ScalarT u, ScalarT um, RealT rising, RealT falling);
        static __attribute__((always_inline)) inline ScalarT limitedRate(ScalarT x, ScalarT rate, RealT lower, ScalarT upper);
        static RealT                                         restingGap(RealT rate);

        __attribute__((always_inline)) inline ScalarT rectifierVoltage(ScalarT ec1, ScalarT alphar, ScalarT idcr) const;
        __attribute__((always_inline)) inline ScalarT inverterVoltage(ScalarT ec2, ScalarT alphai, ScalarT idci, ScalarT sb) const;
        __attribute__((always_inline)) inline ScalarT extinctionCosine(ScalarT ec2, ScalarT alphai, ScalarT idci) const;
        __attribute__((always_inline)) inline ScalarT maxInverterAngle(ScalarT vm2, ScalarT xf, ScalarT xe, ScalarT cosref) const;
        __attribute__((always_inline)) inline ScalarT currentOrder(ScalarT um, ScalarT ia, ScalarT idcref, ScalarT iaux) const;
        __attribute__((always_inline)) inline ScalarT voltageError(ScalarT vm) const;
        __attribute__((always_inline)) inline ScalarT angleRate(ScalarT alpha, ScalarT command, ScalarT lower, ScalarT upper, RealT lag) const;

        RealT extinctionAngle() const;

        RealT ir1_{ZERO<RealT>};
        RealT ii1_{ZERO<RealT>};
        RealT ir2_{ZERO<RealT>};
        RealT ii2_{ZERO<RealT>};
        RealT udc_{ZERO<RealT>};
        RealT idc_{ZERO<RealT>};
        RealT idcref_{ZERO<RealT>};
        RealT iaux_{ZERO<RealT>};
        RealT cosref_{ONE<RealT>};
        RealT Vrate_{static_cast<RealT>(500.0)};
        RealT Irate_{static_cast<RealT>(2000.0)};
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
        bool  Flag_{true};
        RealT Talpr_{static_cast<RealT>(0.01)};
        RealT Kir_{static_cast<RealT>(2000.0)};
        RealT Kpr_{static_cast<RealT>(60.0)};
        RealT Alpha_max_r_{static_cast<RealT>(150.0)};
        RealT Alpha_min_r_{static_cast<RealT>(5.0)};
        RealT Idc_margin_r_{ZERO<RealT>};
        RealT maxc_{static_cast<RealT>(0.02)};
        RealT minc_{static_cast<RealT>(-0.05)};
        RealT rmax_{static_cast<RealT>(5000.0)};
        RealT rmin_{static_cast<RealT>(-1000.0)};
        RealT Tr_{static_cast<RealT>(0.005)};
        RealT Talpi_{static_cast<RealT>(0.01)};
        RealT Kii_{static_cast<RealT>(1000.0)};
        RealT Kpi_{static_cast<RealT>(30.0)};
        RealT Kcos_{static_cast<RealT>(0.2)};
        RealT Kref_{ONE<RealT>};
        RealT Tref_{static_cast<RealT>(0.02)};
        RealT Kmax_{static_cast<RealT>(0.1)};
        RealT Tmax_{static_cast<RealT>(0.02)};
        RealT cosmin_i_{static_cast<RealT>(0.95)};
        RealT Alpha_min_i_{static_cast<RealT>(100.0)};
        RealT Idc_margin_i_{static_cast<RealT>(0.1)};
        RealT Imax1_{static_cast<RealT>(0.3)};
        RealT Imax2_{static_cast<RealT>(1.1)};
        RealT V1_{static_cast<RealT>(0.2)};
        RealT V2_{static_cast<RealT>(0.7)};
        RealT Tur_{static_cast<RealT>(0.1)};
        RealT Tdr_{static_cast<RealT>(0.02)};
        RealT Tui_{static_cast<RealT>(0.1)};
        RealT Tdi_{static_cast<RealT>(0.02)};
        RealT Imax_lim_{static_cast<RealT>(1.2)};
        RealT Imin_lim_{static_cast<RealT>(0.4)};
        RealT max_err_{static_cast<RealT>(0.1)};
        RealT min_err_{static_cast<RealT>(-0.5)};
        RealT Tvd_{static_cast<RealT>(0.1)};
        RealT Vac_ref_{static_cast<RealT>(0.85)};
        RealT alpha_max_ram_{static_cast<RealT>(60.0)};
        RealT Tram_{static_cast<RealT>(0.2)};
        RealT Vram_{static_cast<RealT>(0.7)};
        RealT Ttram_{static_cast<RealT>(0.1)};
        RealT Lline_{static_cast<RealT>(1200.0)};
        RealT Lsmr_rec_{static_cast<RealT>(300.0)};
        RealT Lsmr_inv_{static_cast<RealT>(300.0)};
        RealT C_{static_cast<RealT>(26.0)};
        RealT gamma_cf_{static_cast<RealT>(10.0)};
        RealT Tcf_{static_cast<RealT>(0.034)};
        RealT Vac_ucf_{static_cast<RealT>(0.9)};

        /// Derived from the parameters and the initial operating point
        RealT ibase_{ZERO<RealT>};
        RealT kr_{ZERO<RealT>};
        RealT ki_{ZERO<RealT>};
        RealT xr_{ZERO<RealT>};
        RealT xi_{ZERO<RealT>};
        RealT rr_{ZERO<RealT>};
        RealT ri_{ZERO<RealT>};
        RealT udr_{ZERO<RealT>};
        RealT udi_{ZERO<RealT>};
        RealT rdc_{ZERO<RealT>};
        RealT wr_{ZERO<RealT>};
        RealT wi_{ZERO<RealT>};
        RealT wc_{ZERO<RealT>};
        RealT s_c_{ZERO<RealT>};
        RealT um_r_{ZERO<RealT>};
        RealT um_i_{ZERO<RealT>};
        RealT s_ac_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT kir_{ZERO<RealT>};
        RealT kpr_{ZERO<RealT>};
        RealT kii_{ZERO<RealT>};
        RealT kpi_{ZERO<RealT>};
        RealT alphamax_r_{ZERO<RealT>};
        RealT alphamin_r_{ZERO<RealT>};
        RealT alphamin_i_{ZERO<RealT>};
        RealT alpha_ram_{ZERO<RealT>};
        RealT cbeta_min_{ZERO<RealT>};
        RealT ratemax_{ZERO<RealT>};
        RealT ratemin_{ZERO<RealT>};
        RealT m_b_{ZERO<RealT>};
        RealT cos_b_{ZERO<RealT>};
        RealT kb_{ZERO<RealT>};
        RealT kva_{ZERO<RealT>};
        RealT kvb_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
