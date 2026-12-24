/**
 * @file Wtgtb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGTB drive-train model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTB/WtgtbData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wtgtb`.
      enum class WtgtbInternalVariables : size_t
      {
        OMEGAT, ///< \f$\omega_t\f$ Turbine speed
        TWIST,  ///< \f$\theta_\mathrm{shaft}\f$ Shaft angle
        OMEGAG, ///< \f$\omega_g\f$ Generator speed
        DELTAG, ///< \f$\delta_g\f$ Generator angle
        PF,     ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
      };

      /// External variables of a `Wtgtb`.
      enum class WtgtbExternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
      };

      enum class WtgtbCouplingTerms : size_t
      {
      };

      /**
       * @brief Two-mass wind-turbine drive-train model with generator damping and optional mechanical power from the electrical power.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgtb : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WtgtbData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgtb, WtgtbData>;

        static constexpr auto OMEGAT = static_cast<size_t>(WtgtbInternalVariables::OMEGAT);
        static constexpr auto TWIST  = static_cast<size_t>(WtgtbInternalVariables::TWIST);
        static constexpr auto OMEGAG = static_cast<size_t>(WtgtbInternalVariables::OMEGAG);
        static constexpr auto DELTAG = static_cast<size_t>(WtgtbInternalVariables::DELTAG);
        static constexpr auto PF     = static_cast<size_t>(WtgtbInternalVariables::PF);

        static constexpr auto PMECH = static_cast<size_t>(WtgtbExternalVariables::PMECH);
        static constexpr auto PELEC = static_cast<size_t>(WtgtbExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = WTGTB_MANIFEST;

        explicit Wtgtb(const ModelDataT& data);
        ~Wtgtb() override;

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
        RealT DShaft_{static_cast<RealT>(1.5)};
        RealT KShaft_{static_cast<RealT>(100.0)};
        RealT MWCap_{static_cast<RealT>(100.0)};
        RealT W0_{ONE<RealT>};
        RealT Tp_{static_cast<RealT>(10.0)};
        RealT Damp_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT two_mass_{ZERO<RealT>};
        RealT gain_gen_{ZERO<RealT>};
        RealT compliance_{ZERO<RealT>};
        RealT pmech_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
