/**
 * @file Oel4c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL4C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL4C/Oel4cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Oel4c`.
      enum class Oel4cInternalVariables : size_t
      {
        XI,   ///< \f$x_I\f$ Integral state
        QTF,  ///< \f$Q_\mathrm{TF}\f$ Measured reactive power (component base)
        VOEL, ///< \f$V_\mathrm{oel}\f$ Limiter output
      };

      /// External variables of a `Oel4c`.
      enum class Oel4cExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Machine terminal current, real component on system base
        II, ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VR,
        VI,
      };

      enum class Oel4cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE OEL4C over-excitation limiter model for the reactive power.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel4c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Oel4cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel4c, Oel4cData>;

        static constexpr auto XI   = static_cast<size_t>(Oel4cInternalVariables::XI);
        static constexpr auto QTF  = static_cast<size_t>(Oel4cInternalVariables::QTF);
        static constexpr auto VOEL = static_cast<size_t>(Oel4cInternalVariables::VOEL);

        static constexpr auto IR = static_cast<size_t>(Oel4cExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(Oel4cExternalVariables::II);
        static constexpr auto VR = static_cast<size_t>(Oel4cExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(Oel4cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = OEL4C_MANIFEST;

        explicit Oel4c(const ModelDataT& data);
        ~Oel4c() override;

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

        RealT voel_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Qref_{static_cast<RealT>(0.75)};
        RealT TDelay_{ZERO<RealT>};
        RealT Kp_{static_cast<RealT>(0.1)};
        RealT Ki_{static_cast<RealT>(0.1)};
        RealT Vmin_{static_cast<RealT>(-0.2)};

        /// Derived from the parameters and the initial operating point
        RealT Tq_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
