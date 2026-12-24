/**
 * @file Var1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the VAR1 var controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR1/Var1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Var1`.
      enum class Var1InternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Exciter voltage reference
        QT,   ///< \f$Q_T\f$ Machine reactive power (component base)
      };

      /// External variables of a `Var1`.
      enum class Var1ExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter output
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter output
        VSCL, ///< \f$V_\mathrm{scl}\f$ Stator current limiter output
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive power reference on system base
        VR,
        VI,
      };

      enum class Var1CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 1 var controller model with a voltage adjuster.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Var1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Var1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Var1, Var1Data>;

        static constexpr auto VREF = static_cast<size_t>(Var1InternalVariables::VREF);
        static constexpr auto QT   = static_cast<size_t>(Var1InternalVariables::QT);

        static constexpr auto IR   = static_cast<size_t>(Var1ExternalVariables::IR);
        static constexpr auto II   = static_cast<size_t>(Var1ExternalVariables::II);
        static constexpr auto VUEL = static_cast<size_t>(Var1ExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(Var1ExternalVariables::VOEL);
        static constexpr auto VSCL = static_cast<size_t>(Var1ExternalVariables::VSCL);
        static constexpr auto QREF = static_cast<size_t>(Var1ExternalVariables::QREF);
        static constexpr auto VR   = static_cast<size_t>(Var1ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Var1ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = VAR1_MANIFEST;

        explicit Var1(const ModelDataT& data);
        ~Var1() override;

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

        RealT vref_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT vscl_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  VADJF_{true};
        RealT Tslew_{static_cast<RealT>(300.0)};
        RealT VREFmax_{static_cast<RealT>(1.1)};
        RealT VREFmin_{static_cast<RealT>(0.9)};
        RealT Ton_{ZERO<RealT>};
        RealT Toff_{ZERO<RealT>};
        RealT VITmin_{static_cast<RealT>(0.1)};
        RealT VVTmin_{static_cast<RealT>(0.95)};
        RealT VVTmax_{static_cast<RealT>(1.05)};
        RealT VVARC_BW_{static_cast<RealT>(0.02)};
        RealT TVARC_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT it_on_{ZERO<RealT>};
        RealT GI_{ZERO<RealT>};
        RealT EPSLIM_{ZERO<RealT>};
        RealT Vua_{ZERO<RealT>};
        RealT Voa_{ZERO<RealT>};
        RealT Vsi_{ZERO<RealT>};
        RealT KN_{ZERO<RealT>};
        RealT KS_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};
        RealT vscl_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
