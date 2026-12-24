/**
 * @file Gastd.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GASTD governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTD/GastdData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Gastd`.
      enum class GastdInternalVariables : size_t
      {
        XVALVE, ///< \f$x_V\f$ Fuel-valve state (component base)
        XFLOW,  ///< \f$x_F\f$ Fuel-flow state (component base)
        XTEMP,  ///< \f$x_T\f$ Exhaust-temperature state (component base)
        VLOAD,  ///< \f$V_D\f$ Speed/load fuel demand (component base)
        VTEMP,  ///< \f$V_T\f$ Temperature-limit fuel demand (component base)
        VLV,    ///< \f$V\f$ Low-value gate output (component base)
        PMECH,  ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Gastd`.
      enum class GastdExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      enum class GastdCouplingTerms : size_t
      {
      };

      /**
       * @brief Gas turbine-governor model with exhaust-temperature limiting and a speed deadband.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Gastd : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename GastdData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Gastd, GastdData>;

        static constexpr auto XVALVE = static_cast<size_t>(GastdInternalVariables::XVALVE);
        static constexpr auto XFLOW  = static_cast<size_t>(GastdInternalVariables::XFLOW);
        static constexpr auto XTEMP  = static_cast<size_t>(GastdInternalVariables::XTEMP);
        static constexpr auto VLOAD  = static_cast<size_t>(GastdInternalVariables::VLOAD);
        static constexpr auto VTEMP  = static_cast<size_t>(GastdInternalVariables::VTEMP);
        static constexpr auto VLV    = static_cast<size_t>(GastdInternalVariables::VLV);
        static constexpr auto PMECH  = static_cast<size_t>(GastdInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(GastdExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(GastdExternalVariables::PREF);

      public:
        static constexpr const auto& manifest = GASTD_MANIFEST;

        explicit Gastd(const ModelDataT& data);
        ~Gastd() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT R_{static_cast<RealT>(0.05)};
        RealT T1_{static_cast<RealT>(0.4)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT T3_{static_cast<RealT>(3.0)};
        RealT At_{ONE<RealT>};
        RealT Kt_{static_cast<RealT>(2.0)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
        RealT Dturb_{ZERO<RealT>};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT s_valve_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
