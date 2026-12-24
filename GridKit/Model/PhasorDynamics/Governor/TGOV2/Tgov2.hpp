/**
 * @file Tgov2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TGOV2 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV2/Tgov2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Tgov2`.
      enum class Tgov2InternalVariables : size_t
      {
        VT,    ///< \f$V\f$ Throttle position (component base)
        PRH,   ///< \f$P_\mathrm{RH}\f$ Reheat pressure (component base)
        PIV,   ///< \f$P_\mathrm{IV}\f$ Reheat power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Tgov2`.
      enum class Tgov2ExternalVariables : size_t
      {
        OMEGA,  ///< \f$\omega\f$ Machine speed deviation
        IVALVE, ///< \f$v\f$ Intercept valve position
        PREF,   ///< \f$P^\mathrm{ref}\f$ Speed-load reference on system base
        PAUX,   ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Tgov2CouplingTerms : size_t
      {
      };

      /**
       * @brief Steam turbine-governor model with an intercept valve for fast valving.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Tgov2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Tgov2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Tgov2, Tgov2Data>;

        static constexpr auto VT    = static_cast<size_t>(Tgov2InternalVariables::VT);
        static constexpr auto PRH   = static_cast<size_t>(Tgov2InternalVariables::PRH);
        static constexpr auto PIV   = static_cast<size_t>(Tgov2InternalVariables::PIV);
        static constexpr auto PMECH = static_cast<size_t>(Tgov2InternalVariables::PMECH);

        static constexpr auto OMEGA  = static_cast<size_t>(Tgov2ExternalVariables::OMEGA);
        static constexpr auto IVALVE = static_cast<size_t>(Tgov2ExternalVariables::IVALVE);
        static constexpr auto PREF   = static_cast<size_t>(Tgov2ExternalVariables::PREF);
        static constexpr auto PAUX   = static_cast<size_t>(Tgov2ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = TGOV2_MANIFEST;

        explicit Tgov2(const ModelDataT& data);
        ~Tgov2() override;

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
        RealT ivalve_{ONE<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT R_{static_cast<RealT>(0.05)};
        RealT T1_{static_cast<RealT>(0.3)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
        RealT K_{static_cast<RealT>(0.3)};
        RealT T3_{static_cast<RealT>(8.0)};
        RealT Dt_{ZERO<RealT>};
        RealT Tt_{static_cast<RealT>(0.1)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
