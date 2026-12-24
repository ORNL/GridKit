/**
 * @file Wt3t.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT3T drive-train model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T/Wt3tData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wt3t`.
      enum class Wt3tInternalVariables : size_t
      {
        OMEGAT, ///< \f$\omega_t\f$ Turbine speed
        TTW,    ///< \f$T_\mathrm{tw}\f$ Shaft spring torque (component base)
        OMEGAG, ///< \f$\omega_g\f$ Generator speed
        DELTAG, ///< \f$\delta_g\f$ Generator angle
        PMECH,  ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Wt3t`.
      enum class Wt3tExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        THETA, ///< \f$\theta\f$ Blade pitch angle
        PM0,   ///< \f$P_{\mathrm{m}0}\f$ Mechanical power at the initial pitch on system base
      };

      enum class Wt3tCouplingTerms : size_t
      {
      };

      /**
       * @brief Type 3 wind-turbine aerodynamic and drive-train model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt3t : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt3tData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt3t, Wt3tData>;

        static constexpr auto OMEGAT = static_cast<size_t>(Wt3tInternalVariables::OMEGAT);
        static constexpr auto TTW    = static_cast<size_t>(Wt3tInternalVariables::TTW);
        static constexpr auto OMEGAG = static_cast<size_t>(Wt3tInternalVariables::OMEGAG);
        static constexpr auto DELTAG = static_cast<size_t>(Wt3tInternalVariables::DELTAG);
        static constexpr auto PMECH  = static_cast<size_t>(Wt3tInternalVariables::PMECH);

        static constexpr auto PELEC = static_cast<size_t>(Wt3tExternalVariables::PELEC);
        static constexpr auto THETA = static_cast<size_t>(Wt3tExternalVariables::THETA);
        static constexpr auto PM0   = static_cast<size_t>(Wt3tExternalVariables::PM0);

      public:
        static constexpr const auto& manifest = WT3T_MANIFEST;

        explicit Wt3t(const ModelDataT& data);
        ~Wt3t() override;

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

        RealT speedg_{ZERO<RealT>};
        RealT speedt_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT theta_{ZERO<RealT>};
        RealT pm0_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT VW_{static_cast<RealT>(1.25)};
        RealT H_{static_cast<RealT>(4.94)};
        RealT Damp_{ZERO<RealT>};
        RealT Kaero_{static_cast<RealT>(0.007)};
        RealT Theta2_{static_cast<RealT>(21.98)};
        RealT Htfrac_{static_cast<RealT>(0.875)};
        RealT Freq1_{static_cast<RealT>(1.8)};
        RealT DShaft_{static_cast<RealT>(1.5)};

        /// Derived from the parameters and the initial operating point
        RealT two_mass_{ZERO<RealT>};
        RealT Ht_{ZERO<RealT>};
        RealT Hg_{ZERO<RealT>};
        RealT gain_gen_{ZERO<RealT>};
        RealT stiffness_{ZERO<RealT>};
        RealT damping_{ZERO<RealT>};
        RealT pitch_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
