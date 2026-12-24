/**
 * @file Pauxss1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PAUXSS1A auxiliary power controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PAUXSS1A/Pauxss1aData.hpp>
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
      /// Internal variables of a `Pauxss1a`.
      enum class Pauxss1aInternalVariables : size_t
      {
        X6,   ///< \f$x_6\f$ Transducer state
        X5,   ///< \f$x_5\f$ Washout state
        N1,   ///< \f$x_\mathrm{N1}\f$ First filter state
        N2,   ///< \f$x_\mathrm{N2}\f$ Second filter state
        X2,   ///< \f$x_2\f$ First lead-lag state
        X4,   ///< \f$x_4\f$ Second lead-lag state
        PAUX, ///< \f$P^\mathrm{aux}\f$ Auxiliary power (system base)
      };

      /// External signal variables of a `Pauxss1a`.
      enum class Pauxss1aExternalVariables : size_t
      {
        FREQ,    ///< \f$f\f$ Bus frequency, absolute per unit
        PELEC,   ///< \f$P_\mathrm{e}\f$ Generator electrical power on system base
        PBRANCH, ///< \f$P_\mathrm{branch}\f$ Branch active power on system base
      };

      /**
       * @brief Single-input auxiliary power controller model with a washout and a notch filter.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pauxss1a : public Component<scalar_type, index_type>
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
        using ModelDataT   = Pauxss1aData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pauxss1a, Pauxss1aData>;

      public:
        explicit Pauxss1a(const ModelDataT& data);
        ~Pauxss1a();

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
        IdxT  FlowDir_{1};
        IdxT  Ics_{1};
        RealT A1_{ZERO<RealT>};
        RealT A2_{ZERO<RealT>};
        RealT T1_{ZERO<RealT>};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T3_{ZERO<RealT>};
        RealT T4_{static_cast<RealT>(0.02)};
        RealT T5_{static_cast<RealT>(10.0)};
        RealT T6_{static_cast<RealT>(0.02)};
        RealT Ks_{static_cast<RealT>(-10.0)};
        RealT Lsmax_{static_cast<RealT>(0.05)};
        RealT Lsmin_{static_cast<RealT>(-0.05)};

        /// Derived from the parameters and the initial operating point
        RealT freq_in_{ZERO<RealT>};
        RealT pelec_in_{ZERO<RealT>};
        RealT branch_in_{ZERO<RealT>};
        RealT second_on_{ZERO<RealT>};
        RealT G1_{ZERO<RealT>};
        RealT G2_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT freq_set_{ONE<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pbranch_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
