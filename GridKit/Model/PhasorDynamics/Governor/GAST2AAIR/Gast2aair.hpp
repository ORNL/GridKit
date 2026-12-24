/**
 * @file Gast2aair.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GAST2AAIR governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GAST2AAIR/Gast2aairData.hpp>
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
      /// Internal variables of a `Gast2aair`.
      enum class Gast2aairInternalVariables : size_t
      {
        XG,    ///< \f$x_G\f$ Speed governor state (component base)
        XV,    ///< \f$x_V\f$ Valve position (component base)
        WF,    ///< \f$W_f\f$ Fuel flow (component base)
        XRS,   ///< \f$x_\mathrm{rs}\f$ Radiation-shield temperature
        TEX,   ///< \f$T_\mathrm{ex}\f$ Measured exhaust temperature
        XTC,   ///< \f$x_T\f$ Temperature control state (component base)
        WF2,   ///< \f$w_{f2}\f$ Turbine fuel flow (component base)
        VCE,   ///< \f$V_\mathrm{ce}\f$ Selected fuel demand (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External signal variables of a `Gast2aair`.
      enum class Gast2aairExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /**
       * @brief Gas turbine-governor model with a speed governor and an exhaust-temperature control corrected for air temperature.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Gast2aair : public Component<scalar_type, index_type>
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
        using ModelDataT   = Gast2aairData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Gast2aair, Gast2aairData>;

      public:
        explicit Gast2aair(const ModelDataT& data);
        ~Gast2aair();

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

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT W_{static_cast<RealT>(25.0)};
        RealT X_{ZERO<RealT>};
        RealT Y_{static_cast<RealT>(0.05)};
        IdxT  Z_{1};
        RealT Etd_{ZERO<RealT>};
        RealT Tcd_{static_cast<RealT>(0.2)};
        RealT T_{ZERO<RealT>};
        RealT MaxLimit_{static_cast<RealT>(1.5)};
        RealT MinLimit_{static_cast<RealT>(-0.1)};
        RealT Ecr_{ZERO<RealT>};
        RealT K3_{static_cast<RealT>(0.77)};
        RealT A_{ONE<RealT>};
        RealT B_{static_cast<RealT>(0.05)};
        RealT C_{ONE<RealT>};
        RealT TauF_{static_cast<RealT>(0.4)};
        RealT Kf_{ZERO<RealT>};
        RealT K5_{static_cast<RealT>(0.2)};
        RealT K4_{static_cast<RealT>(0.8)};
        RealT T3_{static_cast<RealT>(15.0)};
        RealT T4_{static_cast<RealT>(2.5)};
        RealT TauT_{static_cast<RealT>(450.0)};
        RealT T5_{static_cast<RealT>(3.3)};
        RealT Af1_{static_cast<RealT>(700.0)};
        RealT Bf1_{static_cast<RealT>(550.0)};
        RealT Af2_{static_cast<RealT>(-0.3)};
        RealT Bf2_{static_cast<RealT>(1.3)};
        RealT Cf2_{static_cast<RealT>(0.5)};
        RealT Tr_{static_cast<RealT>(950.0)};
        RealT K6_{static_cast<RealT>(0.23)};
        RealT Tc_{static_cast<RealT>(950.0)};
        RealT Cf1_{static_cast<RealT>(0.6)};
        RealT AirTemp_{static_cast<RealT>(59.0)};
        RealT AirTempNom_{static_cast<RealT>(59.0)};

        /// Derived from the parameters and the initial operating point
        RealT droop_on_{ZERO<RealT>};
        RealT tair_{ZERO<RealT>};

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
