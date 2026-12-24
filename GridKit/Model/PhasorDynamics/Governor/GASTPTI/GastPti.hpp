/**
 * @file GastPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GASTPTI governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables and residual rows of a `GastPti`.
      enum class GastPtiInternalVariables : size_t
      {
        XVALVE, ///< \f$x_V\f$ Differential fuel-valve state on component base [p.u.]
        XFLOW,  ///< \f$x_F\f$ Differential fuel-flow state on component base [p.u.]
        XTEMP,  ///< \f$x_T\f$ Differential exhaust-temperature feedback state on component base [p.u.]
        VLOAD,  ///< \f$V_D\f$ Algebraic speed/load fuel demand on component base [p.u.]
        VTEMP,  ///< \f$V_T\f$ Algebraic temperature-limit demand on component base [p.u.]
        VLV,    ///< \f$V\f$ Algebraic smooth low-value selector output on component base [p.u.]
      };

      /// External signal variables read or initialized by a `GastPti`.
      enum class GastPtiExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation [p.u.]
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power/load reference on system base [p.u.]
      };

      enum class GastPtiCouplingTerms : size_t
      {
        PMECH, ///< \f$P_{\text{m}}\f$ Algebraic mechanical-power output on system base [p.u.]
      };

      /**
       * @brief Gas turbine governor with speed droop, three turbine lags, and
       *        exhaust-temperature limiting.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class GastPti : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::va_system_base_;

      private:
        using ScalarT             = scalar_type;
        using IdxT                = index_type;
        using RealT               = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT          = typename GastPtiData<RealT, IdxT>::View;
        using MonitorT            = Model::VariableMonitor<GastPti, GastPtiData>;
        using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
        using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;

        static constexpr auto XVALVE = static_cast<size_t>(GastPtiInternalVariables::XVALVE);
        static constexpr auto XFLOW  = static_cast<size_t>(GastPtiInternalVariables::XFLOW);
        static constexpr auto XTEMP  = static_cast<size_t>(GastPtiInternalVariables::XTEMP);
        static constexpr auto VLOAD  = static_cast<size_t>(GastPtiInternalVariables::VLOAD);
        static constexpr auto VTEMP  = static_cast<size_t>(GastPtiInternalVariables::VTEMP);
        static constexpr auto VLV    = static_cast<size_t>(GastPtiInternalVariables::VLV);

        static constexpr auto OMEGA = static_cast<size_t>(GastPtiExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(GastPtiExternalVariables::PREF);

        static constexpr auto PMECH = static_cast<size_t>(GastPtiCouplingTerms::PMECH);

      public:
        static constexpr const auto& manifest = GASTPTI_MANIFEST;

        explicit GastPti(const ModelDataT& data);
        ~GastPti();

        int  setGridKitComponentID(IdxT component_id) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

        [[gnu::always_inline]] inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        bool floorTimeConstant(RealT& value);
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT R_{static_cast<RealT>(0.05)};
        RealT T1_{static_cast<RealT>(0.4)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT T3_{static_cast<RealT>(3.0)};
        RealT At_{ONE<RealT>};
        RealT Kt_{static_cast<RealT>(2.0)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
        RealT Dturb_{ZERO<RealT>};
        RealT s_valve_{ONE<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        /// Device operating point on system base.
        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
