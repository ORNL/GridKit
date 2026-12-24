/**
 * @file Wtgta.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGTA drive-train model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTA/WtgtaData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wtgta`.
      enum class WtgtaInternalVariables : size_t
      {
        OMEGAT, ///< \f$\omega_t\f$ Turbine speed
        TWIST,  ///< \f$\theta_\mathrm{shaft}\f$ Shaft angle
        OMEGAG, ///< \f$\omega_g\f$ Generator speed
        DELTAG, ///< \f$\delta_g\f$ Generator angle
      };

      /// External variables of a `Wtgta`.
      enum class WtgtaExternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
      };

      enum class WtgtaCouplingTerms : size_t
      {
      };

      /**
       * @brief Two-mass wind-turbine drive-train model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgta : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WtgtaData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgta, WtgtaData>;

        static constexpr auto OMEGAT = static_cast<size_t>(WtgtaInternalVariables::OMEGAT);
        static constexpr auto TWIST  = static_cast<size_t>(WtgtaInternalVariables::TWIST);
        static constexpr auto OMEGAG = static_cast<size_t>(WtgtaInternalVariables::OMEGAG);
        static constexpr auto DELTAG = static_cast<size_t>(WtgtaInternalVariables::DELTAG);

        static constexpr auto PMECH = static_cast<size_t>(WtgtaExternalVariables::PMECH);
        static constexpr auto PELEC = static_cast<size_t>(WtgtaExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = WTGTA_MANIFEST;

        explicit Wtgta(const ModelDataT& data);
        ~Wtgta() override;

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

        RealT speedt_{ZERO<RealT>};
        RealT speedg_{ZERO<RealT>};
        RealT pmech_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT Ht_{static_cast<RealT>(4.5)};
        RealT Hg_{static_cast<RealT>(0.6)};
        RealT Dshaft_{static_cast<RealT>(1.5)};
        RealT Kshaft_{static_cast<RealT>(100.0)};
        RealT MWCap_{static_cast<RealT>(100.0)};
        RealT W0_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT two_mass_{ZERO<RealT>};
        RealT gain_gen_{ZERO<RealT>};
        RealT compliance_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
