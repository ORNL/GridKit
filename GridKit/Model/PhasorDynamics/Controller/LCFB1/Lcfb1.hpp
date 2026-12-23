/**
 * @file Lcfb1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LCFB1 turbine load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1/Lcfb1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Controller
    {
      /// Internal variables of a `Lcfb1`.
      enum class Lcfb1InternalVariables : size_t
      {
        PF,   ///< \f$P_\mathrm{f}\f$ Filtered generator power (component base)
        XI,   ///< \f$x_I\f$ Load-control integrator
        ERR,  ///< \f$e\f$ Limited control error (component base)
        PREF, ///< \f$P^\mathrm{ref}\f$ Governor reference (system base)
      };

      /// External signal variables of a `Lcfb1`.
      enum class Lcfb1ExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Generator electrical power on system base
        FREQ,   ///< \f$f\f$ Bus frequency, absolute per unit
        PMWSET, ///< \f$P_\mathrm{mwset}\f$ Generator power setpoint on system base
      };

      /**
       * @brief Turbine load controller model with a frequency bias.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Lcfb1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Lcfb1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Lcfb1, Lcfb1Data>;

      public:
        explicit Lcfb1(const ModelDataT& data);
        ~Lcfb1();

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

        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  Type_{0};
        bool  FrequencyBiasFlag_{false};
        bool  PowerControlFlag_{true};
        RealT db_{ZERO<RealT>};
        RealT emax_{static_cast<RealT>(0.02)};
        RealT Fb_{ZERO<RealT>};
        RealT Kp_{ZERO<RealT>};
        RealT Ki_{static_cast<RealT>(0.02)};
        RealT Tpelec_{ONE<RealT>};
        RealT Irmax_{static_cast<RealT>(0.2)};
        RealT Kdrp_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT bias_on_{ZERO<RealT>};
        RealT power_on_{ZERO<RealT>};
        RealT Kout_{ZERO<RealT>};
        RealT Pref0_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT freq_set_{ONE<RealT>};
        ScalarT pmwset_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
