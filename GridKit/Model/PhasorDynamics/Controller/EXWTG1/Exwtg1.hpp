/**
 * @file Exwtg1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXWTG1 rotor-resistance control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTG1/Exwtg1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Exwtg1`.
      enum class Exwtg1InternalVariables : size_t
      {
        XR,   ///< \f$x_R\f$ Resistance state
        XW,   ///< \f$x_W\f$ Speed regulator state
        XD,   ///< \f$x_\mathrm{DP}\f$ Washout state (component base)
        REXT, ///< \f$R_\mathrm{ext}\f$ External rotor resistance (component base)
      };

      /// External variables of a `Exwtg1`.
      enum class Exwtg1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Rotor speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference, deviation from synchronous speed
        RREF,  ///< \f$R_\mathrm{ref}\f$ External rotor resistance reference
      };

      enum class Exwtg1CouplingTerms : size_t
      {
      };

      /**
       * @brief Rotor-resistance control model of a wound-rotor induction generator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exwtg1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exwtg1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exwtg1, Exwtg1Data>;

        static constexpr auto XR   = static_cast<size_t>(Exwtg1InternalVariables::XR);
        static constexpr auto XW   = static_cast<size_t>(Exwtg1InternalVariables::XW);
        static constexpr auto XD   = static_cast<size_t>(Exwtg1InternalVariables::XD);
        static constexpr auto REXT = static_cast<size_t>(Exwtg1InternalVariables::REXT);

        static constexpr auto OMEGA = static_cast<size_t>(Exwtg1ExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Exwtg1ExternalVariables::PELEC);
        static constexpr auto WREF  = static_cast<size_t>(Exwtg1ExternalVariables::WREF);
        static constexpr auto RREF  = static_cast<size_t>(Exwtg1ExternalVariables::RREF);

      public:
        static constexpr const auto& manifest = EXWTG1_MANIFEST;

        explicit Exwtg1(const ModelDataT& data);
        ~Exwtg1() override;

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

        RealT rext_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT wref_{ZERO<RealT>};
        RealT rref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Ta_{static_cast<RealT>(0.05)};
        RealT Kdp_{static_cast<RealT>(0.01)};
        RealT Tdp_{static_cast<RealT>(0.1)};
        RealT Kw_{ONE<RealT>};
        RealT Tw1_{ONE<RealT>};
        RealT Tw2_{static_cast<RealT>(5.0)};
        RealT Rmax_{static_cast<RealT>(0.1)};
        RealT Rmin_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT dR_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
