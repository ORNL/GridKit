/**
 * @file Var2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the VAR2 var controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR2/Var2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Var2`.
      enum class Var2InternalVariables : size_t
      {
        XI,   ///< \f$x_I\f$ Integral state
        QT,   ///< \f$Q_T\f$ Machine reactive power (component base)
        VREF, ///< \f$V_\mathrm{ref}\f$ Exciter voltage reference
      };

      /// External variables of a `Var2`.
      enum class Var2ExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter output
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter output
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive power reference on system base
        VR,
        VI,
      };

      enum class Var2CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 2 var controller model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Var2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Var2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Var2, Var2Data>;

        static constexpr auto XI   = static_cast<size_t>(Var2InternalVariables::XI);
        static constexpr auto QT   = static_cast<size_t>(Var2InternalVariables::QT);
        static constexpr auto VREF = static_cast<size_t>(Var2InternalVariables::VREF);

        static constexpr auto IR   = static_cast<size_t>(Var2ExternalVariables::IR);
        static constexpr auto II   = static_cast<size_t>(Var2ExternalVariables::II);
        static constexpr auto VUEL = static_cast<size_t>(Var2ExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(Var2ExternalVariables::VOEL);
        static constexpr auto QREF = static_cast<size_t>(Var2ExternalVariables::QREF);
        static constexpr auto VR   = static_cast<size_t>(Var2ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Var2ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = VAR2_MANIFEST;

        explicit Var2(const ModelDataT& data);
        ~Var2() override;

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
        RealT qref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT VITmin_{static_cast<RealT>(0.1)};
        RealT VVTmin_{static_cast<RealT>(0.95)};
        RealT VVTmax_{static_cast<RealT>(1.05)};
        RealT KPvar_{static_cast<RealT>(0.05)};
        RealT KIvar_{static_cast<RealT>(0.1)};
        RealT VVARLMT_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT it_on_{ZERO<RealT>};
        RealT GI_{ZERO<RealT>};
        RealT EPSLIM_{ZERO<RealT>};
        RealT Vua_{ZERO<RealT>};
        RealT Voa_{ZERO<RealT>};
        RealT Vrefi_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
