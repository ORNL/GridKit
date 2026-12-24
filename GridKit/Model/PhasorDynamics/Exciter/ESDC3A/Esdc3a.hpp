/**
 * @file Esdc3a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESDC3A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC3A/Esdc3aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esdc3a`.
      enum class Esdc3aInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Exciter voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VRH, ///< \f$V_\mathrm{RH}\f$ Rheostat setting
        EV,  ///< \f$e_V\f$ Voltage error
        VR,  ///< \f$VREAL\f$ Regulator output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esdc3a`.
      enum class Esdc3aExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VREAL,
        VIMAG,
      };

      enum class Esdc3aCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE DC3A DC-commutator excitation-system model with a noncontinuous regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esdc3a : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Esdc3aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esdc3a, Esdc3aData>;

        static constexpr auto VE  = static_cast<size_t>(Esdc3aInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(Esdc3aInternalVariables::VC);
        static constexpr auto VRH = static_cast<size_t>(Esdc3aInternalVariables::VRH);
        static constexpr auto EV  = static_cast<size_t>(Esdc3aInternalVariables::EV);
        static constexpr auto VR  = static_cast<size_t>(Esdc3aInternalVariables::VR);
        static constexpr auto EFD = static_cast<size_t>(Esdc3aInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Esdc3aExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Esdc3aExternalVariables::VREF);
        static constexpr auto VREAL = static_cast<size_t>(Esdc3aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esdc3aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESDC3A_MANIFEST;

        explicit Esdc3a(const ModelDataT& data);
        ~Esdc3a() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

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

        RealT efd_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Trh_{static_cast<RealT>(120.0)};
        RealT Kv_{static_cast<RealT>(0.05)};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Ke_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(3.375)};
        RealT SE1_{static_cast<RealT>(0.267)};
        RealT E2_{static_cast<RealT>(3.15)};
        RealT SE2_{static_cast<RealT>(0.068)};
        bool  Spdmlt_{false};
        bool  exclim_{true};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT lim_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
