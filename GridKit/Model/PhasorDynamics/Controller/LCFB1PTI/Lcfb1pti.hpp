/**
 * @file Lcfb1pti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LCFB1PTI turbine load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1PTI/Lcfb1ptiData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Lcfb1pti`.
      enum class Lcfb1ptiInternalVariables : size_t
      {
        PF,   ///< \f$P_\mathrm{f}\f$ Filtered generator power (component base)
        XI,   ///< \f$x_I\f$ Load-control integrator
        ERR,  ///< \f$e\f$ Limited control error (component base)
        PREF, ///< \f$P^\mathrm{ref}\f$ Governor reference (system base)
      };

      /// External variables of a `Lcfb1pti`.
      enum class Lcfb1ptiExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Generator electrical power on system base
        FREQ,   ///< \f$f\f$ Bus frequency, absolute per unit
        PMWSET, ///< \f$P_\mathrm{mwset}\f$ Generator power setpoint on system base
      };

      enum class Lcfb1ptiCouplingTerms : size_t
      {
      };

      /**
       * @brief PSS/E turbine load controller model with a frequency bias.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Lcfb1pti : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Lcfb1ptiData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Lcfb1pti, Lcfb1ptiData>;

        static constexpr auto PF   = static_cast<size_t>(Lcfb1ptiInternalVariables::PF);
        static constexpr auto XI   = static_cast<size_t>(Lcfb1ptiInternalVariables::XI);
        static constexpr auto ERR  = static_cast<size_t>(Lcfb1ptiInternalVariables::ERR);
        static constexpr auto PREF = static_cast<size_t>(Lcfb1ptiInternalVariables::PREF);

        static constexpr auto PELEC  = static_cast<size_t>(Lcfb1ptiExternalVariables::PELEC);
        static constexpr auto FREQ   = static_cast<size_t>(Lcfb1ptiExternalVariables::FREQ);
        static constexpr auto PMWSET = static_cast<size_t>(Lcfb1ptiExternalVariables::PMWSET);

      public:
        static constexpr const auto& manifest = LCFB1PTI_MANIFEST;

        explicit Lcfb1pti(const ModelDataT& data);
        ~Lcfb1pti() override;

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

        RealT pref_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT pmwset_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  Type_{0};
        bool  FrequencyBiasFlag_{false};
        bool  PowerControlFlag_{true};
        RealT db_{ZERO<RealT>};
        RealT emax_{static_cast<RealT>(0.02)};
        RealT Fb_{ZERO<RealT>};
        RealT Kp_{ZERO<RealT>};
        RealT Ki_{static_cast<RealT>(0.02)};
        RealT Tpelec_{ONE<RealT>};
        RealT Irmax_{static_cast<RealT>(0.2)};

        /// Derived from the parameters and the initial operating point
        RealT bias_on_{ZERO<RealT>};
        RealT power_on_{ZERO<RealT>};
        RealT Pref0_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
