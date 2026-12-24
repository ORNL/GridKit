/**
 * @file Wt12t1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT12T1 drive-train model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT12T1/Wt12t1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wt12t1`.
      enum class Wt12t1InternalVariables : size_t
      {
        OMEGAT, ///< \f$\omega_t\f$ Turbine speed deviation
        TWIST,  ///< \f$\theta_\mathrm{shaft}\f$ Shaft angle
        OMEGAG, ///< \f$\omega_g\f$ Generator speed deviation
        DELTAG, ///< \f$\delta_g\f$ Generator angle deviation
      };

      /// External variables of a `Wt12t1`.
      enum class Wt12t1ExternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
      };

      enum class Wt12t1CouplingTerms : size_t
      {
      };

      /**
       * @brief Two-mass drive-train model of type 1 and type 2 wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt12t1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt12t1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt12t1, Wt12t1Data>;

        static constexpr auto OMEGAT = static_cast<size_t>(Wt12t1InternalVariables::OMEGAT);
        static constexpr auto TWIST  = static_cast<size_t>(Wt12t1InternalVariables::TWIST);
        static constexpr auto OMEGAG = static_cast<size_t>(Wt12t1InternalVariables::OMEGAG);
        static constexpr auto DELTAG = static_cast<size_t>(Wt12t1InternalVariables::DELTAG);

        static constexpr auto PMECH = static_cast<size_t>(Wt12t1ExternalVariables::PMECH);
        static constexpr auto PELEC = static_cast<size_t>(Wt12t1ExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = WT12T1_MANIFEST;

        explicit Wt12t1(const ModelDataT& data);
        ~Wt12t1() override;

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
        RealT mva_{static_cast<RealT>(100.0)};
        RealT H_{static_cast<RealT>(5.3)};
        RealT Damp_{ZERO<RealT>};
        RealT Htfrac_{static_cast<RealT>(0.92)};
        RealT Freq1_{static_cast<RealT>(5.0)};
        RealT DShaft_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT two_mass_{ZERO<RealT>};
        RealT Ht_{ZERO<RealT>};
        RealT Hg_{ZERO<RealT>};
        RealT Ks_{ZERO<RealT>};
        RealT slip_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
