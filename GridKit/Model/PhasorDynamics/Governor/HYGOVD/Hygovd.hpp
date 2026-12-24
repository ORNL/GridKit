/**
 * @file Hygovd.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the HYGOVD governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVD/HygovdData.hpp>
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
      /// Internal variables of a `Hygovd`.
      enum class HygovdInternalVariables : size_t
      {
        XN,    ///< \f$x_\mathrm{n}\f$ Speed lead-lag state
        XF,    ///< \f$x_\mathrm{f}\f$ Governor error filter output (component base)
        C,     ///< \f$c\f$ Desired gate position (component base)
        G,     ///< \f$g\f$ Gate position (component base)
        Q,     ///< \f$q\f$ Turbine flow (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Gate-curve power (component base)
        HEAD,  ///< \f$H\f$ Turbine head (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Hygovd`.
      enum class HygovdExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief Hydro turbine-governor model with a speed deadband, temporary droop and a nonlinear penstock.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Hygovd : public Component<scalar_type, index_type>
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
        using ModelDataT   = HygovdData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Hygovd, HygovdData>;

      public:
        explicit Hygovd(const ModelDataT& data);
        ~Hygovd();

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

        /// Bisect a bracketed nondecreasing residual to machine rounding.
        template <typename FuncT>
        static RealT bisect(RealT a, RealT b, FuncT residual);

        /// Evaluate the gate-to-power curve.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT Rperm_{static_cast<RealT>(0.04)};
        RealT Rtemp_{static_cast<RealT>(0.3)};
        RealT Tr_{static_cast<RealT>(5.0)};
        RealT Tf_{static_cast<RealT>(0.05)};
        RealT Tg_{static_cast<RealT>(0.5)};
        RealT Velm_{static_cast<RealT>(0.2)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Tw_{ONE<RealT>};
        RealT At_{static_cast<RealT>(1.2)};
        RealT Dturb_{static_cast<RealT>(0.5)};
        RealT Qnl_{static_cast<RealT>(0.05)};
        RealT Tn_{ZERO<RealT>};
        RealT Tnp_{ZERO<RealT>};
        RealT db1_{ZERO<RealT>};
        RealT db2_{ZERO<RealT>};
        RealT Hdam_{ONE<RealT>};
        RealT Gv0_{ZERO<RealT>};
        RealT Gv1_{ZERO<RealT>};
        RealT Gv2_{ZERO<RealT>};
        RealT Gv3_{ZERO<RealT>};
        RealT Gv4_{ZERO<RealT>};
        RealT Gv5_{ZERO<RealT>};
        RealT Pgv0_{ZERO<RealT>};
        RealT Pgv1_{ZERO<RealT>};
        RealT Pgv2_{ZERO<RealT>};
        RealT Pgv3_{ZERO<RealT>};
        RealT Pgv4_{ZERO<RealT>};
        RealT Pgv5_{ZERO<RealT>};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT rise_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
