/**
 * @file Bbgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BBGOV1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BBGOV1/Bbgov1Data.hpp>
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
      /// Internal variables of a `Bbgov1`.
      enum class Bbgov1InternalVariables : size_t
      {
        XG,    ///< \f$x_G\f$ Setpoint integrator (component base)
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered power feedback (component base)
        XI,    ///< \f$x_\mathrm{I}\f$ Power controller integrator (component base)
        XD,    ///< \f$x_D\f$ Valve demand (component base)
        P4,    ///< \f$P_4\f$ Turbine inlet power (component base)
        P5,    ///< \f$P_5\f$ Reheater power (component base)
        P6,    ///< \f$P_6\f$ Second stage power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Bbgov1`.
      enum class Bbgov1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief European steam turbine-governor model with a rate-limited setpoint and a power controller.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bbgov1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Bbgov1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bbgov1, Bbgov1Data>;

      public:
        explicit Bbgov1(const ModelDataT& data);
        ~Bbgov1();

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

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT fcut_{ZERO<RealT>};
        RealT Ks_{static_cast<RealT>(20.0)};
        RealT Kls_{static_cast<RealT>(0.1)};
        RealT Kg_{static_cast<RealT>(0.02)};
        RealT Kp_{ONE<RealT>};
        RealT Tn_{static_cast<RealT>(10.0)};
        RealT Kd_{ONE<RealT>};
        RealT Td_{static_cast<RealT>(0.1)};
        RealT T4_{static_cast<RealT>(0.3)};
        RealT K2_{static_cast<RealT>(0.7)};
        RealT T5_{static_cast<RealT>(8.0)};
        RealT K3_{static_cast<RealT>(0.4)};
        RealT T6_{static_cast<RealT>(0.5)};
        RealT T1_{static_cast<RealT>(0.1)};
        IdxT  Switch_{0};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT inlet_on_{ZERO<RealT>};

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
