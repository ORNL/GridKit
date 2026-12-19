/**
 * @file Aerodynamics.hpp
 * @brief Aerodynamics computes wind turbine mechanical power from wind speed, turbine speed, and blade pitch.
 */
#pragma once

#include <memory>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/Aerodynamics/AerodynamicsData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class AerodynamicsInternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power [p.u.]
      };

      enum class AerodynamicsExternalVariables : size_t
      {
        WINDSPEED, ///< \f$v\f$ Wind speed [m/s]
        OMEGAT,    ///< \f$\omega_\mathrm{t}\f$ Turbine speed deviation [p.u.]
        PITCH,     ///< \f$\theta\f$ Blade pitch angle [deg]
      };

      /// Aerodynamics computes wind turbine mechanical power from wind speed, turbine speed, and blade pitch.
      template <typename scalar_type, typename index_type>
      class Aerodynamics : public Component<scalar_type, index_type>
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

        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = AerodynamicsData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Aerodynamics, AerodynamicsData>;
        using InternalVariablesT = AerodynamicsInternalVariables;
        using ExternalVariablesT = AerodynamicsExternalVariables;

      public:
        explicit Aerodynamics(const ModelDataT& data);
        ~Aerodynamics() override;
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
        void                      setDerivedParameters();
        ScalarT                   windSpeed() const;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        RealT radius_{};
        RealT rho_{1.225};
        RealT omega_rated_{};
        IdxT  turbines_{1};
        RealT cutin_{3.0};
        RealT cutout_{25.0};

        RealT area_{};

        // Supplied operating point
        RealT windspeed_{};
        RealT tspeed_{};
        RealT pitch_{};
        RealT pmech_{};
      };
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
