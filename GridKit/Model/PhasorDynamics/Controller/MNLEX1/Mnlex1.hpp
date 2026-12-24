/**
 * @file Mnlex1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MNLEX1 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX1/Mnlex1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Mnlex1`.
      enum class Mnlex1InternalVariables : size_t
      {
        XM,   ///< \f$x_M\f$ Limiter lag state
        XF,   ///< \f$x_F\f$ Rate feedback state
        EU,   ///< \f$e_U\f$ Limiter error
        VUEL, ///< \f$V_\mathrm{uel}\f$ Limiter output
      };

      /// External variables of a `Mnlex1`.
      enum class Mnlex1ExternalVariables : size_t
      {
        IR,  ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,  ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        VR,
        VI,
      };

      enum class Mnlex1CouplingTerms : size_t
      {
      };

      /**
       * @brief Minimum-excitation limiter model with a field-current characteristic.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Mnlex1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Mnlex1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Mnlex1, Mnlex1Data>;

        static constexpr auto XM   = static_cast<size_t>(Mnlex1InternalVariables::XM);
        static constexpr auto XF   = static_cast<size_t>(Mnlex1InternalVariables::XF);
        static constexpr auto EU   = static_cast<size_t>(Mnlex1InternalVariables::EU);
        static constexpr auto VUEL = static_cast<size_t>(Mnlex1InternalVariables::VUEL);

        static constexpr auto IR  = static_cast<size_t>(Mnlex1ExternalVariables::IR);
        static constexpr auto II  = static_cast<size_t>(Mnlex1ExternalVariables::II);
        static constexpr auto IFD = static_cast<size_t>(Mnlex1ExternalVariables::IFD);
        static constexpr auto EFD = static_cast<size_t>(Mnlex1ExternalVariables::EFD);
        static constexpr auto VR  = static_cast<size_t>(Mnlex1ExternalVariables::VR);
        static constexpr auto VI  = static_cast<size_t>(Mnlex1ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = MNLEX1_MANIFEST;

        explicit Mnlex1(const ModelDataT& data);
        ~Mnlex1() override;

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
        RealT ifd_{ZERO<RealT>};
        RealT efd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Kf2_{ZERO<RealT>};
        RealT Tf2_{ONE<RealT>};
        RealT Km_{static_cast<RealT>(0.5)};
        RealT Tm_{static_cast<RealT>(0.1)};
        RealT Melmax_{static_cast<RealT>(0.2)};
        RealT K_{static_cast<RealT>(2.0)};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
