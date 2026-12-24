/**
 * @file Pauxss1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PAUXSS1A auxiliary power controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PAUXSS1A/Pauxss1aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Pauxss1a`.
      enum class Pauxss1aInternalVariables : size_t
      {
        X6,   ///< \f$x_6\f$ Transducer state
        X5,   ///< \f$x_5\f$ Washout state
        N1,   ///< \f$x_\mathrm{N1}\f$ First filter state
        N2,   ///< \f$x_\mathrm{N2}\f$ Second filter state
        X2,   ///< \f$x_2\f$ First lead-lag state
        X4,   ///< \f$x_4\f$ Second lead-lag state
        PAUX, ///< \f$P^\mathrm{aux}\f$ Auxiliary power (system base)
      };

      /// External variables of a `Pauxss1a`.
      enum class Pauxss1aExternalVariables : size_t
      {
        FREQ,    ///< \f$f\f$ Bus frequency, absolute per unit
        PELEC,   ///< \f$P_\mathrm{e}\f$ Generator electrical power on system base
        PBRANCH, ///< \f$P_\mathrm{branch}\f$ Branch active power on system base
      };

      enum class Pauxss1aCouplingTerms : size_t
      {
      };

      /**
       * @brief Single-input auxiliary power controller model with a washout and a notch filter.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pauxss1a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Pauxss1aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pauxss1a, Pauxss1aData>;

        static constexpr auto X6   = static_cast<size_t>(Pauxss1aInternalVariables::X6);
        static constexpr auto X5   = static_cast<size_t>(Pauxss1aInternalVariables::X5);
        static constexpr auto N1   = static_cast<size_t>(Pauxss1aInternalVariables::N1);
        static constexpr auto N2   = static_cast<size_t>(Pauxss1aInternalVariables::N2);
        static constexpr auto X2   = static_cast<size_t>(Pauxss1aInternalVariables::X2);
        static constexpr auto X4   = static_cast<size_t>(Pauxss1aInternalVariables::X4);
        static constexpr auto PAUX = static_cast<size_t>(Pauxss1aInternalVariables::PAUX);

        static constexpr auto FREQ    = static_cast<size_t>(Pauxss1aExternalVariables::FREQ);
        static constexpr auto PELEC   = static_cast<size_t>(Pauxss1aExternalVariables::PELEC);
        static constexpr auto PBRANCH = static_cast<size_t>(Pauxss1aExternalVariables::PBRANCH);

      public:
        static constexpr const auto& manifest = PAUXSS1A_MANIFEST;

        explicit Pauxss1a(const ModelDataT& data);
        ~Pauxss1a() override;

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

        RealT paux_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  FlowDir_{1};
        IdxT  Ics_{1};
        RealT A1_{ZERO<RealT>};
        RealT A2_{ZERO<RealT>};
        RealT T1_{ZERO<RealT>};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T3_{ZERO<RealT>};
        RealT T4_{static_cast<RealT>(0.02)};
        RealT T5_{static_cast<RealT>(10.0)};
        RealT T6_{static_cast<RealT>(0.02)};
        RealT Ks_{static_cast<RealT>(-10.0)};
        RealT Lsmax_{static_cast<RealT>(0.05)};
        RealT Lsmin_{static_cast<RealT>(-0.05)};

        /// Derived from the parameters and the initial operating point
        RealT freq_in_{ZERO<RealT>};
        RealT pelec_in_{ZERO<RealT>};
        RealT branch_in_{ZERO<RealT>};
        RealT second_on_{ZERO<RealT>};
        RealT G1_{ZERO<RealT>};
        RealT G2_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
