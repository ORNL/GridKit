/**
 * @file Uel1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the UEL1 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL1/Uel1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Uel1`.
      enum class Uel1InternalVariables : size_t
      {
        XUI,  ///< \f$x_\mathrm{UI}\f$ PI controller integral state
        X1,   ///< \f$x_1\f$ First lead-lag state
        X2,   ///< \f$x_2\f$ Second lead-lag state
        EU,   ///< \f$e_U\f$ Limiter error
        VUI,  ///< \f$V_\mathrm{UI}\f$ Limited PI controller output
        VUEL, ///< \f$V_\mathrm{uel}\f$ Limiter output
      };

      /// External variables of a `Uel1`.
      enum class Uel1ExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Machine terminal current, real component on system base
        II, ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VF, ///< \f$V_F\f$ Excitation-system stabilizer signal
        VR,
        VI,
      };

      enum class Uel1CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE UEL1 circular-characteristic under-excitation limiter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Uel1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Uel1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Uel1, Uel1Data>;

        static constexpr auto XUI  = static_cast<size_t>(Uel1InternalVariables::XUI);
        static constexpr auto X1   = static_cast<size_t>(Uel1InternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(Uel1InternalVariables::X2);
        static constexpr auto EU   = static_cast<size_t>(Uel1InternalVariables::EU);
        static constexpr auto VUI  = static_cast<size_t>(Uel1InternalVariables::VUI);
        static constexpr auto VUEL = static_cast<size_t>(Uel1InternalVariables::VUEL);

        static constexpr auto IR = static_cast<size_t>(Uel1ExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(Uel1ExternalVariables::II);
        static constexpr auto VF = static_cast<size_t>(Uel1ExternalVariables::VF);
        static constexpr auto VR = static_cast<size_t>(Uel1ExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(Uel1ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = UEL1_MANIFEST;

        explicit Uel1(const ModelDataT& data);
        ~Uel1() override;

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

        RealT vuel_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT vf_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Kur_{static_cast<RealT>(1.95)};
        RealT Kuc_{static_cast<RealT>(1.38)};
        RealT Kuf_{ZERO<RealT>};
        RealT Vurmax_{static_cast<RealT>(5.8)};
        RealT Vucmax_{static_cast<RealT>(5.8)};
        RealT Kui_{ZERO<RealT>};
        RealT Kul_{static_cast<RealT>(100.0)};
        RealT Vuimax_{static_cast<RealT>(18.0)};
        RealT Vuimin_{static_cast<RealT>(-18.0)};
        RealT Tu1_{ZERO<RealT>};
        RealT Tu2_{static_cast<RealT>(0.05)};
        RealT Tu3_{ZERO<RealT>};
        RealT Tu4_{ZERO<RealT>};
        RealT Vulmax_{static_cast<RealT>(18.0)};
        RealT Vulmin_{static_cast<RealT>(-18.0)};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
