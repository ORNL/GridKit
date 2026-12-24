/**
 * @file Degov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DEGOV1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV1/Degov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Governor
    {
      /// Internal variables of a `Degov1`.
      enum class Degov1InternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Control-box output state
        X2,    ///< \f$x_2\f$ Control-box rate state
        X3,    ///< \f$x_3\f$ Actuator lead-lag state
        X4,    ///< \f$x_4\f$ Actuator servo state
        TQ,    ///< \f$T_\mathrm{q}\f$ Engine torque (component base)
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Degov1`.
      enum class Degov1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief Woodward diesel governor model with a throttle or power droop.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Degov1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Degov1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Degov1, Degov1Data>;

      public:
        explicit Degov1(const ModelDataT& data);
        ~Degov1();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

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

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        IdxT  DroopControl_{0};
        RealT T1_{static_cast<RealT>(0.01)};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T3_{static_cast<RealT>(0.2)};
        RealT K_{static_cast<RealT>(40.0)};
        RealT T4_{static_cast<RealT>(0.25)};
        RealT T5_{static_cast<RealT>(0.009)};
        RealT T6_{static_cast<RealT>(0.0384)};
        RealT Td_{ZERO<RealT>};
        RealT Tmax_{static_cast<RealT>(1.1)};
        RealT Tmin_{ZERO<RealT>};
        RealT Droop_{static_cast<RealT>(0.05)};
        RealT Te_{static_cast<RealT>(0.1)};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT lead_{ZERO<RealT>};
        RealT power_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
