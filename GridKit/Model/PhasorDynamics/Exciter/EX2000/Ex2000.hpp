/**
 * @file Ex2000.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EX2000 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000Data.hpp>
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
      /// Internal variables of a `Ex2000`.
      enum class Ex2000InternalVariables : size_t
      {
        VE,   ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XA,   ///< \f$x_A\f$ Amplifier integral state
        XR,   ///< \f$x_R\f$ Voltage-regulator integral state
        IQ,   ///< \f$I_Q\f$ Reactive terminal current (component base)
        VSUM, ///< \f$V_\Sigma\f$ Compensated voltage reference
        VRL,  ///< \f$V_\mathrm{RL}\f$ Limited voltage reference
        EV,   ///< \f$e_V\f$ Voltage error
        VPI,  ///< \f$V_\mathrm{PI}\f$ Voltage-regulator output
        EA,   ///< \f$e_A\f$ Amplifier error
        VA,   ///< \f$V_A\f$ Amplifier output
        VR,   ///< \f$V_R\f$ Exciter field voltage
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Ex2000`.
      enum class Ex2000ExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
      };

      /**
       * @brief GE EX2000 alternator-rectifier excitation-system model with cascaded PI regulators.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ex2000 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Ex2000Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ex2000, Ex2000Data>;

      public:
        explicit Ex2000(const ModelDataT& data);
        ~Ex2000();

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
        bool  FCL_{false};
        bool  MinGate2_{false};
        RealT Kpr_{static_cast<RealT>(4.24)};
        RealT Kir_{static_cast<RealT>(4.24)};
        RealT Vrmax_{static_cast<RealT>(5.79)};
        RealT Vrmin_{static_cast<RealT>(-5.79)};
        RealT Kpa_{static_cast<RealT>(65.36)};
        RealT Kia_{static_cast<RealT>(59.69)};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-0.95)};
        RealT Kp_{static_cast<RealT>(4.96)};
        RealT Kl_{static_cast<RealT>(10.0)};
        RealT Te_{static_cast<RealT>(1.1)};
        RealT Vfemax_{static_cast<RealT>(6.9)};
        RealT Ke_{ONE<RealT>};
        RealT Kc_{static_cast<RealT>(0.18)};
        RealT Kd_{static_cast<RealT>(0.02)};
        RealT KF1_{static_cast<RealT>(0.212)};
        RealT KF2_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(6.3)};
        RealT SE1_{static_cast<RealT>(0.44)};
        RealT E2_{static_cast<RealT>(3.02)};
        RealT SE2_{static_cast<RealT>(0.075)};
        RealT Kvhz_{static_cast<RealT>(1.1)};
        RealT Krcc_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Vemin_{ZERO<RealT>};
        RealT Reflimp_{static_cast<RealT>(1.2)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT vhz_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ifd_set_{ZERO<RealT>};
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT freq_set_{ONE<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT vs_set_{ZERO<RealT>};
        ScalarT vuel_set_{ZERO<RealT>};
        ScalarT voel_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
