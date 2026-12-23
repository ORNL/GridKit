/**
 * @file Rexs.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REXS exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/RexsData.hpp>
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
      /// Internal variables of a `Rexs`.
      enum class RexsInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XP,  ///< \f$x_P\f$ Field-current bridge state
        XI,  ///< \f$x_I\f$ Field-current regulator integral state
        XA,  ///< \f$x_A\f$ Voltage-regulator lag state
        XV,  ///< \f$x_V\f$ Voltage-regulator integral state
        X1,  ///< \f$x_1\f$ First lead-lag state
        X2,  ///< \f$x_2\f$ Second lead-lag state
        XF,  ///< \f$x_F\f$ Rate feedback state
        XFL, ///< \f$x_\mathrm{FL}\f$ Feedback lead-lag state
        EV,  ///< \f$e_V\f$ Limited voltage error
        VR,  ///< \f$V_R\f$ Limited voltage-regulator output
        VP,  ///< \f$V_P\f$ Limited field-current bridge output
        IFE, ///< \f$I_\mathrm{FE}\f$ Exciter field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Rexs`.
      enum class RexsExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
      };

      /**
       * @brief General-purpose rotating excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Rexs : public Component<scalar_type, index_type>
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
        using ModelDataT   = RexsData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Rexs, RexsData>;

      public:
        explicit Rexs(const ModelDataT& data);
        ~Rexs();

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

        /// Smooth anti-windup derivative above a fixed lower bound.
        static __attribute__((always_inline)) inline ScalarT awmin(ScalarT x, ScalarT f, RealT xmin);

        /// Smooth anti-windup derivative between moving limits.
        static __attribute__((always_inline)) inline ScalarT awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

        /// Rectifier loading factor.
        static __attribute__((always_inline)) inline ScalarT rectifier(ScalarT in);

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Solve the source voltage behind a loaded rectifier.
        RealT rectifierSource(RealT target, RealT drop) const;

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Kvp_{static_cast<RealT>(2800.0)};
        RealT Kvi_{ZERO<RealT>};
        RealT ViMax_{static_cast<RealT>(0.1)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Tb1_{ZERO<RealT>};
        RealT Tc1_{ZERO<RealT>};
        RealT Tb2_{ZERO<RealT>};
        RealT Tc2_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(47.0)};
        RealT Vrmin_{static_cast<RealT>(-20.0)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};
        RealT Tf1_{ZERO<RealT>};
        RealT Tf2_{ZERO<RealT>};
        IdxT  Fbf_{1};
        RealT Kip_{ONE<RealT>};
        RealT Kii_{ZERO<RealT>};
        RealT Tp_{ZERO<RealT>};
        RealT VfMax_{static_cast<RealT>(47.0)};
        RealT VfMin_{static_cast<RealT>(-20.0)};
        RealT Kh_{ZERO<RealT>};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Kc_{static_cast<RealT>(0.05)};
        RealT Kd_{static_cast<RealT>(2.0)};
        RealT E1_{static_cast<RealT>(3.0)};
        RealT SE1_{static_cast<RealT>(0.0001)};
        RealT E2_{static_cast<RealT>(4.0)};
        RealT SE2_{static_cast<RealT>(0.001)};
        RealT Nvphz_{ZERO<RealT>};
        RealT Kvphz_{ZERO<RealT>};
        bool  Flimf_{false};
        RealT Xc_{ZERO<RealT>};
        RealT VcMax_{ZERO<RealT>};
        RealT Kefd_{ZERO<RealT>};
        IdxT  Limflg_{0};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT fb0_{ZERO<RealT>};
        RealT fb1_{ZERO<RealT>};
        RealT fb2_{ZERO<RealT>};
        RealT lim_on_{ZERO<RealT>};
        RealT cmp_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT ifd_set_{ZERO<RealT>};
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
