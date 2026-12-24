/**
 * @file Ac10c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC10C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC10C/Ac10cData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Exciter
    {
      /// Internal variables of a `Ac10c`.
      enum class Ac10cInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XN1,   ///< \f$x_{N1}\f$ Regulator lead-lag state 1
        XN2,   ///< \f$x_{N2}\f$ Regulator lead-lag state 2
        XP1,   ///< \f$x_{P1}\f$ Stabilizer lead-lag state 1
        XP2,   ///< \f$x_{P2}\f$ Stabilizer lead-lag state 2
        XU1,   ///< \f$x_{U1}\f$ Under-excitation lead-lag state 1
        XU2,   ///< \f$x_{U2}\f$ Under-excitation lead-lag state 2
        XO1,   ///< \f$x_{O1}\f$ Over-excitation lead-lag state 1
        XO2,   ///< \f$x_{O2}\f$ Over-excitation lead-lag state 2
        XEXC,  ///< \f$x_\mathrm{EXC}\f$ Current control feedback state
        XFE,   ///< \f$x_\mathrm{FE}\f$ Exciter field-current limiter state
        XCR,   ///< \f$x_\mathrm{CR}\f$ Current control lead-lag state
        LIM,   ///< \f$s_L\f$ Limiter activity
        VHV1,  ///< \f$V_\mathrm{HV1}\f$ High-value gate output at the error
        ER,    ///< \f$e_R\f$ Regulator input
        VN2,   ///< \f$V_{N2}\f$ Regulator lead-lag output 2
        VU2,   ///< \f$V_{U2}\f$ Under-excitation lead-lag output 2
        VO2,   ///< \f$V_{O2}\f$ Over-excitation lead-lag output 2
        VR,    ///< \f$V_R\f$ Regulator output
        VHV2,  ///< \f$V_\mathrm{HV2}\f$ High-value gate output
        VR1,   ///< \f$V_\mathrm{R1}\f$ Current control input
        VCR,   ///< \f$V_\mathrm{CR}\f$ Current control lead-lag output
        VR2,   ///< \f$V_\mathrm{R2}\f$ Current control output
        VB1,   ///< \f$V_\mathrm{B1}\f$ Rectified voltage of the first source
        VB2,   ///< \f$V_\mathrm{B2}\f$ Rectified voltage of the second source
        EFE,   ///< \f$E_\mathrm{FE}\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Ac10c`.
      enum class Ac10cExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega\f$ Machine speed deviation
        IFD,     ///< \f$I_\mathrm{fd}\f$ Machine field current
        IR,      ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,      ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VREF,    ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,      ///< \f$V_S\f$ Stabilizer input signal
        VUEL,    ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,    ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VSCL,    ///< \f$V_\mathrm{scl}\f$ Stator-current limiter summation input
        VSCLUEL, ///< \f$V_\mathrm{sclu}\f$ Stator-current limiter under-excitation gate input
        VSCLOEL, ///< \f$V_\mathrm{sclo}\f$ Stator-current limiter over-excitation gate input
      };

      /**
       * @brief IEEE AC10C alternator-rectifier excitation-system model with limiter-dependent lead-lag paths, field-current control, and two power sources.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac10c : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Ac10cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac10c, Ac10cData>;

      public:
        explicit Ac10c(const ModelDataT& data);
        ~Ac10c();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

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
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Smooth anti-windup derivative of the limited alternator voltage.
        static __attribute__((always_inline)) inline ScalarT awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax);

        /// Rectifier loading factor.
        static __attribute__((always_inline)) inline ScalarT rectifier(ScalarT in);

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Solve the source voltage behind a loaded rectifier.
        RealT rectifierSource(RealT target, RealT drop) const;

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth high-value gate.
        RealT inverseMax(RealT value, RealT other, RealT on) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  OEL_{1};
        IdxT  UEL_{1};
        IdxT  VOS_{1};
        IdxT  SCL_{1};
        RealT Tr_{ZERO<RealT>};
        RealT Kr_{static_cast<RealT>(200.0)};
        RealT TB1_{static_cast<RealT>(10.0)};
        RealT TC1_{ONE<RealT>};
        RealT TB2_{static_cast<RealT>(0.01)};
        RealT TC2_{ZERO<RealT>};
        RealT TUB1_{static_cast<RealT>(10.0)};
        RealT TUC1_{static_cast<RealT>(2.0)};
        RealT TUB2_{static_cast<RealT>(0.01)};
        RealT TUC2_{ZERO<RealT>};
        RealT TOB1_{static_cast<RealT>(2.0)};
        RealT TOC1_{static_cast<RealT>(0.2)};
        RealT TOB2_{static_cast<RealT>(0.01)};
        RealT TOC2_{ZERO<RealT>};
        RealT VRmax_{static_cast<RealT>(10.0)};
        RealT VRmin_{static_cast<RealT>(-10.0)};
        RealT VRSmax_{static_cast<RealT>(2.0)};
        RealT VRSmin_{static_cast<RealT>(-2.0)};
        RealT TE_{static_cast<RealT>(1.1)};
        RealT KC_{static_cast<RealT>(0.18)};
        RealT Kd_{static_cast<RealT>(0.02)};
        RealT Ke_{ONE<RealT>};
        RealT Vfemax_{static_cast<RealT>(6.9)};
        RealT E1_{static_cast<RealT>(6.3)};
        RealT SE1_{static_cast<RealT>(0.44)};
        RealT E2_{static_cast<RealT>(3.02)};
        RealT SE2_{static_cast<RealT>(0.075)};
        IdxT  SW1_{1};
        RealT Kp_{ONE<RealT>};
        RealT ThetaP_{ZERO<RealT>};
        RealT KI_{ZERO<RealT>};
        RealT XL_{ZERO<RealT>};
        RealT KC1_{ZERO<RealT>};
        RealT VbMax1_{static_cast<RealT>(1.5)};
        RealT KI2_{ZERO<RealT>};
        RealT KC2_{ZERO<RealT>};
        RealT VbMax2_{static_cast<RealT>(5.0)};
        IdxT  SWEXC_{2};
        RealT TEXC_{static_cast<RealT>(0.02)};
        RealT KEXC_{ONE<RealT>};
        RealT KCR_{static_cast<RealT>(10.0)};
        RealT Tf1_{ZERO<RealT>};
        RealT Tf2_{static_cast<RealT>(0.01)};
        RealT KVFE_{ONE<RealT>};
        RealT KLIM_{ZERO<RealT>};
        RealT Vfelim_{static_cast<RealT>(6.0)};
        RealT Vemin_{ZERO<RealT>};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT uel3_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT oel3_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT scl3_{ZERO<RealT>};
        RealT vos1_{ZERO<RealT>};
        RealT vos2_{ZERO<RealT>};
        RealT vos3_{ZERO<RealT>};
        RealT src_on_{ZERO<RealT>};
        RealT gvr_{ZERO<RealT>};
        RealT gvi_{ZERO<RealT>};
        RealT gir_{ZERO<RealT>};
        RealT gii_{ZERO<RealT>};
        RealT gdc_{ZERO<RealT>};
        RealT lim_n_{ZERO<RealT>};
        RealT lim_u_{ZERO<RealT>};
        RealT lim_o_{ZERO<RealT>};
        RealT lim_p_{ZERO<RealT>};
        RealT exc_on_{ZERO<RealT>};
        RealT cr_on_{ZERO<RealT>};
        RealT fl_on_{ZERO<RealT>};
        RealT ss_on_{ZERO<RealT>};
        RealT vi_min_{ZERO<RealT>};
        RealT t_lim_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};
        RealT vscluel_on_{ZERO<RealT>};
        RealT vscloel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT ifd_set_{ZERO<RealT>};
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT vuel_set_{ZERO<RealT>};
        ScalarT voel_set_{ZERO<RealT>};
        ScalarT vscl_set_{ZERO<RealT>};
        ScalarT vscluel_set_{ZERO<RealT>};
        ScalarT vscloel_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
