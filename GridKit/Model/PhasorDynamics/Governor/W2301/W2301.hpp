/**
 * @file W2301.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the W2301 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301Data.hpp>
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
      /// Internal variables of a `W2301`.
      enum class W2301InternalVariables : size_t
      {
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered electrical power (component base)
        XI,    ///< \f$x_\mathrm{I}\f$ Speed-control integrator
        GATE,  ///< \f$G\f$ Valve opening
        XT,    ///< \f$x_\mathrm{T}\f$ Turbine lead-lag state (component base)
        XW,    ///< \f$x_\omega\f$ Speed lead state
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `W2301`.
      enum class W2301ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief Woodward 2301 load-sharing speed control with a basic turbine model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class W2301 : public Component<scalar_type, index_type>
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
        using ModelDataT   = W2301Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<W2301, W2301Data>;

      public:
        explicit W2301(const ModelDataT& data);
        ~W2301();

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

        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Alpha_{static_cast<RealT>(0.5)};
        RealT Beta_{static_cast<RealT>(0.5)};
        RealT Rho_{static_cast<RealT>(0.1)};
        RealT Gamma_{static_cast<RealT>(0.05)};
        RealT Gain_{ONE<RealT>};
        RealT TV_{static_cast<RealT>(0.1)};
        RealT Velamx_{ONE<RealT>};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Gnl_{ZERO<RealT>};
        RealT Tturb_{static_cast<RealT>(0.5)};
        RealT D_{ZERO<RealT>};
        RealT Kt_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT ki_{ZERO<RealT>};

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
