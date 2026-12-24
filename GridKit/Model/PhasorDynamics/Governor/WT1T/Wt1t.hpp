/**
 * @file Wt1t.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT1T drive-train model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT1T/Wt1tData.hpp>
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
      /// Internal variables of a `Wt1t`.
      enum class Wt1tInternalVariables : size_t
      {
        OMEGAT, ///< \f$\omega_t\f$ Turbine speed deviation
        TWIST,  ///< \f$\theta_\mathrm{shaft}\f$ Shaft angle
        OMEGAG, ///< \f$\omega_g\f$ Generator speed deviation
        DELTAG, ///< \f$\delta_g\f$ Generator angle deviation
      };

      /// External signal variables of a `Wt1t`.
      enum class Wt1tExternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
      };

      /**
       * @brief Drive-train model of type 1 and type 2 wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt1t : public Component<scalar_type, index_type>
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
        using ModelDataT   = Wt1tData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt1t, Wt1tData>;

      public:
        explicit Wt1t(const ModelDataT& data);
        ~Wt1t();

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

        RealT speedt_{ZERO<RealT>};
        RealT speedg_{ZERO<RealT>};
        RealT pmech_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT H_{static_cast<RealT>(5.3)};
        RealT Damp_{ZERO<RealT>};
        RealT Htfrac_{static_cast<RealT>(0.92)};
        RealT Freq1_{static_cast<RealT>(5.0)};
        RealT DShaft_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT two_mass_{ZERO<RealT>};
        RealT Ht_{ZERO<RealT>};
        RealT Hg_{ZERO<RealT>};
        RealT Kshaft_{ZERO<RealT>};
        RealT damping_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
