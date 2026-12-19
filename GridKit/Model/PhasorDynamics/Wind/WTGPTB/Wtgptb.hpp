/**
 * @file Wtgptb.hpp
 * @brief WTGPTB regulates Type 3 turbine speed and power through blade pitch.
 */
#pragma once

#include <array>
#include <memory>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGPTB/WtgptbData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgptbInternalVariables : size_t
      {
        XPIW,   ///< \f$x_\mathrm{w}^\mathrm{PI}\f$ Speed controller state [deg]
        XPIC,   ///< \f$x_\mathrm{c}^\mathrm{PI}\f$ Power controller state [deg]
        THETA,  ///< \f$\theta\f$ Blade pitch angle [deg]
        EP,     ///< \f$e_P\f$ Power error [p.u.]
        EOMEGA, ///< \f$e_\omega\f$ Compensated speed error [p.u.]
        THETAW, ///< \f$\theta_\mathrm{w}\f$ Speed controller output [deg]
        THETAC, ///< \f$\theta_\mathrm{c}\f$ Power controller output [deg]
      };

      enum class WtgptbExternalVariables : size_t
      {
        OMEGAT,   ///< \f$\omega_\mathrm{t}\f$ Turbine speed deviation [p.u.]
        OMEGAREF, ///< \f$\omega^\mathrm{ref}\f$ Speed reference deviation [p.u.]
        PORD,     ///< \f$P^\mathrm{ord}\f$ Active-power order [p.u.]
        PREF,     ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Plant active-power command [p.u.]
      };

      /// WTGPTB regulates Type 3 turbine speed and power through blade pitch.
      template <typename scalar_type, typename index_type>
      class Wtgptb : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = WtgptbData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Wtgptb, WtgptbData>;
        using InternalVariablesT = WtgptbInternalVariables;
        using ExternalVariablesT = WtgptbExternalVariables;

      public:
        explicit Wtgptb(const ModelDataT& data);
        ~Wtgptb() override;
        int                        setGridKitComponentID(IdxT component_id) override final;
        int                        allocate() override final;
        int                        initialize() override final;
        int                        tagDifferentiable() override final;
        int                        setAbsoluteTolerance(RealT rel_tol) override final;
        int                        evaluateResidual() override final;
        int                        evaluateJacobian() override final;
        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;
        template <typename ValueT>
        [[gnu::always_inline]] inline int evaluateInternalResidual(const ValueT* y, [[maybe_unused]] const ValueT* yp, [[maybe_unused]] const ValueT* wb, const ValueT* ws, ValueT* f);

      private:
        std::vector<std::vector<size_t>> jacobian_rows_;

        void                      initializeParameters(const ModelDataT& data);
        void                      initializeMonitor();
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        RealT mva_{};
        RealT Kpw_{};
        RealT Kpc_{};
        RealT Kiw_{};
        RealT Kic_{};
        RealT Kcc_{};
        RealT Ttheta_{0.3};
        RealT Thetawmin_{-5.0};
        RealT Thetawmax_{30.0};
        RealT Thetacmin_{-5.0};
        RealT Thetacmax_{30.0};
        RealT Thetamin_{0.0};
        RealT Thetamax_{30.0};
        RealT dThetamin_{-10.0};
        RealT dThetamax_{10.0};

        // Supplied operating point
        RealT tspeed_{};
        RealT speedref_{};
        RealT pord_{};
        RealT pref_{};
        RealT pitch_{};
      };
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
