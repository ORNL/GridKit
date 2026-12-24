/**
 * @file Wt12a1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT12A1 aerodynamic model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT12A1/Wt12a1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wt12a1`.
      enum class Wt12a1InternalVariables : size_t
      {
        PF,    ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        XI,    ///< \f$x_I\f$ Controller integrator (component base)
        P1,    ///< \f$P_1\f$ First lag output (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
        ERR,   ///< \f$e\f$ Controller error
        PC,    ///< \f$P_\mathrm{c}\f$ Limited controller output (component base)
      };

      /// External variables of a `Wt12a1`.
      enum class Wt12a1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference, deviation from synchronous speed
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      enum class Wt12a1CouplingTerms : size_t
      {
      };

      /**
       * @brief Pseudo-governor model of type 1 and type 2 wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt12a1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt12a1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt12a1, Wt12a1Data>;

        static constexpr auto PF    = static_cast<size_t>(Wt12a1InternalVariables::PF);
        static constexpr auto XI    = static_cast<size_t>(Wt12a1InternalVariables::XI);
        static constexpr auto P1    = static_cast<size_t>(Wt12a1InternalVariables::P1);
        static constexpr auto PMECH = static_cast<size_t>(Wt12a1InternalVariables::PMECH);
        static constexpr auto ERR   = static_cast<size_t>(Wt12a1InternalVariables::ERR);
        static constexpr auto PC    = static_cast<size_t>(Wt12a1InternalVariables::PC);

        static constexpr auto OMEGA = static_cast<size_t>(Wt12a1ExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Wt12a1ExternalVariables::PELEC);
        static constexpr auto WREF  = static_cast<size_t>(Wt12a1ExternalVariables::WREF);
        static constexpr auto PREF  = static_cast<size_t>(Wt12a1ExternalVariables::PREF);

      public:
        static constexpr const auto& manifest = WT12A1_MANIFEST;

        explicit Wt12a1(const ModelDataT& data);
        ~Wt12a1() override;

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
        RealT pelec_{ZERO<RealT>};
        RealT wref_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Kdroop_{static_cast<RealT>(0.01)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ti_{static_cast<RealT>(0.1)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT Tpe_{static_cast<RealT>(0.1)};
        RealT Pimax_{ONE<RealT>};
        RealT Pimin_{ZERO<RealT>};
        RealT Ki_{ZERO<RealT>};
        RealT Kw_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT KI_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
