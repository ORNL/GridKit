/**
 * @file Exdc2ge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXDC2GE exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2GE/Exdc2geData.hpp>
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
      /// Internal variables of a `Exdc2ge`.
      enum class Exdc2geInternalVariables : size_t
      {
        EFDP, ///< \f$E_\mathrm{fd}'\f$ Exciter field voltage
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XLL,  ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XA,   ///< \f$x_A\f$ Voltage-regulator state
        XF,   ///< \f$x_F\f$ Rate feedback state
        XF2,  ///< \f$x_\mathrm{F2}\f$ Rate feedback lag state
        EV,   ///< \f$e_V\f$ Voltage error
        VR,   ///< \f$V_R\f$ Limited voltage-regulator output
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External signal variables of a `Exdc2ge`.
      enum class Exdc2geExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
      };

      /**
       * @brief IEEE type DC2 DC-commutator excitation-system model with two rate feedback lags.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exdc2ge : public Component<scalar_type, index_type>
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
        using ModelDataT   = Exdc2geData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exdc2ge, Exdc2geData>;

      public:
        explicit Exdc2ge(const ModelDataT& data);
        ~Exdc2ge();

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

        /// Smooth anti-windup derivative between moving limits.
        static __attribute__((always_inline)) inline ScalarT awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(300.0)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(4.95)};
        RealT Vrmin_{static_cast<RealT>(-4.9)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.33)};
        RealT Kf_{static_cast<RealT>(0.1)};
        RealT Tf1_{static_cast<RealT>(0.675)};
        RealT Tf2_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(3.05)};
        RealT SE1_{static_cast<RealT>(0.279)};
        RealT E2_{static_cast<RealT>(2.29)};
        RealT SE2_{static_cast<RealT>(0.117)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Keff_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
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
