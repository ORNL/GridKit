/**
 * @file Wtgara.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGARA aerodynamic model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGARA/WtgaraData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wtgara`.
      enum class WtgaraInternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Wtgara`.
      enum class WtgaraExternalVariables : size_t
      {
        THETA, ///< \f$\theta\f$ Blade pitch angle
        PM0,   ///< \f$P_{\mathrm{m}0}\f$ Mechanical power at the initial pitch on system base
      };

      enum class WtgaraCouplingTerms : size_t
      {
      };

      /**
       * @brief Linearized wind-turbine aerodynamic model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgara : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename WtgaraData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgara, WtgaraData>;

        static constexpr auto PMECH = static_cast<size_t>(WtgaraInternalVariables::PMECH);

        static constexpr auto THETA = static_cast<size_t>(WtgaraExternalVariables::THETA);
        static constexpr auto PM0   = static_cast<size_t>(WtgaraExternalVariables::PM0);

      public:
        static constexpr const auto& manifest = WTGARA_MANIFEST;

        explicit Wtgara(const ModelDataT& data);
        ~Wtgara() override;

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
        RealT theta_{ZERO<RealT>};
        RealT pm0_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(0.007)};
        RealT Theta_{ZERO<RealT>};
        RealT MVABase_{static_cast<RealT>(100.0)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
