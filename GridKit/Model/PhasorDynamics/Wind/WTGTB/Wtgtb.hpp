/**
 * @file Wtgtb.hpp
 * @brief WTGTB emulates the Type 4 drivetrain using filtered electrical power.
 */
#pragma once

#include <array>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGTB/WtgtbData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgtbInternalVariables : size_t
      {
        PMECH,      ///< \f$P_\mathrm{m}\f$ Filtered electrical power [p.u.]
        OMEGAT,     ///< \f$\omega_\mathrm{t}\f$ Turbine speed deviation [p.u.]
        DELTASHAFT, ///< \f$\delta_\mathrm{shaft}\f$ Shaft twist [rad]
        OMEGA,      ///< \f$\omega\f$ Generator speed deviation [p.u.]
        TSHAFT,     ///< \f$T_\mathrm{shaft}\f$ Transmitted shaft torque [p.u.]
      };

      enum class WtgtbExternalVariables : size_t
      {
        PE, ///< \f$P_\mathrm{e}\f$ Electrical power [p.u.]
      };

      /// WTGTB emulates the Type 4 drivetrain using filtered electrical power.
      template <typename scalar_type, typename index_type>
      class Wtgtb : public Component<scalar_type, index_type>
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
        using ModelDataT         = WtgtbData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Wtgtb, WtgtbData>;
        using InternalVariablesT = WtgtbInternalVariables;
        using ExternalVariablesT = WtgtbExternalVariables;

      public:
        explicit Wtgtb(const ModelDataT& data);
        ~Wtgtb() override;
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
        RealT Ht_{};
        RealT Hg_{};
        RealT Dshaft_{};
        RealT Kshaft_{};
        RealT Tp_{};

        // Supplied operating point
        RealT pe_{};
        RealT tspeed_{};
        RealT speed_{};
      };
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
