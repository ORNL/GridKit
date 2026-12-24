/**
 * @file Exst3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXST3 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3/Exst3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exst3`.
      enum class Exst3InternalVariables : size_t
      {
        VR,  ///< \f$VREAL\f$ Inner regulator output
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        VI,  ///< \f$VIMAG\f$ Limited voltage error
        VB,  ///< \f$V_B\f$ Rectified source voltage
        EF,  ///< \f$E_F\f$ Field voltage ahead of the speed multiplier
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exst3`.
      enum class Exst3ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exst3CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type ST3 compound-source static excitation-system model with an inner field-voltage regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exst3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exst3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exst3, Exst3Data>;

        static constexpr auto VR  = static_cast<size_t>(Exst3InternalVariables::VR);
        static constexpr auto VC  = static_cast<size_t>(Exst3InternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(Exst3InternalVariables::XLL);
        static constexpr auto VI  = static_cast<size_t>(Exst3InternalVariables::VI);
        static constexpr auto VB  = static_cast<size_t>(Exst3InternalVariables::VB);
        static constexpr auto EF  = static_cast<size_t>(Exst3InternalVariables::EF);
        static constexpr auto EFD = static_cast<size_t>(Exst3InternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exst3ExternalVariables::OMEGA);
        static constexpr auto IR    = static_cast<size_t>(Exst3ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Exst3ExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(Exst3ExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exst3ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exst3ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exst3ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exst3ExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exst3ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exst3ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXST3_MANIFEST;

        explicit Exst3(const ModelDataT& data);
        ~Exst3() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT ViMax_{static_cast<RealT>(0.2)};
        RealT ViMin_{static_cast<RealT>(-0.2)};
        RealT Kj_{static_cast<RealT>(200.0)};
        RealT Tc_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Ka_{static_cast<RealT>(7.93)};
        RealT Ta_{static_cast<RealT>(0.4)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{ZERO<RealT>};
        RealT Kg_{ONE<RealT>};
        RealT Kp_{static_cast<RealT>(6.15)};
        RealT Ki_{ZERO<RealT>};
        RealT Efdmax_{static_cast<RealT>(6.9)};
        RealT Kc_{static_cast<RealT>(0.2)};
        RealT Xl_{static_cast<RealT>(0.081)};
        RealT VgMax_{static_cast<RealT>(5.8)};
        RealT ThetaPDeg_{ZERO<RealT>};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT Kpr_{ZERO<RealT>};
        RealT Kpi_{ZERO<RealT>};
        RealT Kir_{ZERO<RealT>};
        RealT Kii_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
