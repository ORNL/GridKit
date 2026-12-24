/**
 * @file Wt4t.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT4T power-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT4T/Wt4tData.hpp>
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
      /// Internal variables of a `Wt4t`.
      enum class Wt4tInternalVariables : size_t
      {
        PF,   ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        XI,   ///< \f$x_I\f$ Regulator integrator (component base)
        XF,   ///< \f$x_f\f$ Washout state (component base)
        DP,   ///< \f$\Delta P\f$ Regulator output (component base)
        PORD, ///< \f$P_\mathrm{ord}\f$ Active-power order (system base)
      };

      /// External signal variables of a `Wt4t`.
      enum class Wt4tExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        PREF,  ///< \f$P_\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P_\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief Simplified type 4 wind-turbine power controller.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt4t : public Component<scalar_type, index_type>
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
        using ModelDataT   = Wt4tData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt4t, Wt4tData>;

      public:
        explicit Wt4t(const ModelDataT& data);
        ~Wt4t();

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

        RealT MWCap_{static_cast<RealT>(100.0)};
        RealT Tpw_{static_cast<RealT>(0.05)};
        RealT Kpp_{static_cast<RealT>(0.08)};
        RealT Kip_{static_cast<RealT>(0.1)};
        RealT Tf_{static_cast<RealT>(0.1)};
        RealT Kf_{ZERO<RealT>};
        RealT dPmx_{static_cast<RealT>(0.1)};
        RealT dPmn_{static_cast<RealT>(-0.1)};

        /// Values of unattached signal inputs
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
