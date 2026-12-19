/**
 * @file Wtgtrqa.hpp
 * @brief WTGTRQA regulates generator torque and supplies the Type 3 active-power and speed references.
 */
#pragma once

#include <array>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGTRQA/WtgtrqaData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgtrqaInternalVariables : size_t
      {
        OMEGAREF, ///< \f$\omega^\mathrm{ref}\f$ Speed reference deviation [p.u.]
        PMEAS,    ///< \f$P^\mathrm{meas}\f$ Filtered electrical power [p.u.]
        XPIT,     ///< \f$x_T^\mathrm{PI}\f$ Torque controller state [p.u.]
        ET,       ///< \f$e_T\f$ Torque controller error [p.u.]
        TE,       ///< \f$T_\mathrm{e}\f$ Electrical torque command [p.u.]
        PREF,     ///< \f$P^\mathrm{ref}\f$ Active-power reference [p.u.]
      };

      enum class WtgtrqaExternalVariables : size_t
      {
        PE,    ///< \f$P_\mathrm{e}\f$ Electrical power [p.u.]
        OMEGA, ///< \f$\omega\f$ Generator speed deviation [p.u.]
        PEXT,  ///< \f$P^\mathrm{ext}\f$ Plant active-power command [p.u.]
        SDIP,  ///< \f$s_\mathrm{dip}\f$ Voltage-dip indication [-]
      };

      /// WTGTRQA regulates generator torque and supplies the Type 3 active-power and speed references.
      template <typename scalar_type, typename index_type>
      class Wtgtrqa : public Component<scalar_type, index_type>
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
        using ModelDataT         = WtgtrqaData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Wtgtrqa, WtgtrqaData>;
        using InternalVariablesT = WtgtrqaInternalVariables;
        using ExternalVariablesT = WtgtrqaExternalVariables;

      public:
        explicit Wtgtrqa(const ModelDataT& data);
        ~Wtgtrqa() override;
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
        [[gnu::always_inline]] inline int evaluateInternalResidual(const ScalarT* y, [[maybe_unused]] const ScalarT* yp, [[maybe_unused]] const ScalarT* wb, const ScalarT* ws, ScalarT* f);

      private:
        void                      initializeParameters(const ModelDataT& data);
        void                      initializeMonitor();
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        RealT mva_{};
        bool  Tflag_{false};
        RealT Kpp_{};
        RealT Kip_{};
        RealT Tp_{0.05};
        RealT Twref_{30.0};
        RealT Temin_{0.0};
        RealT Temax_{1.1};
        RealT P1_{0.2};
        RealT P2_{0.4};
        RealT P3_{0.6};
        RealT P4_{0.8};
        RealT Spd1_{0.58};
        RealT Spd2_{0.72};
        RealT Spd3_{0.86};
        RealT Spd4_{1.0};

        // Supplied operating point
        RealT pe_{};
        RealT speed_{};
        RealT pext_{};
        RealT dip_{};
        RealT pref_{};
        RealT speedref_{};
      };
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
