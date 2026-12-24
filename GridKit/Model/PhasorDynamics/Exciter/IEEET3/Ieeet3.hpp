/**
 * @file Ieeet3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEET3 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET3/Ieeet3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ieeet3`.
      enum class Ieeet3InternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VX,  ///< \f$V_X\f$ Source voltage
        VB,  ///< \f$V_B\f$ Limited exciter input
      };

      /// External variables of a `Ieeet3`.
      enum class Ieeet3ExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Ieeet3CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 3 compound-source static excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieeet3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ieeet3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieeet3, Ieeet3Data>;

        static constexpr auto EFD = static_cast<size_t>(Ieeet3InternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(Ieeet3InternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(Ieeet3InternalVariables::VR);
        static constexpr auto XF  = static_cast<size_t>(Ieeet3InternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(Ieeet3InternalVariables::EV);
        static constexpr auto VX  = static_cast<size_t>(Ieeet3InternalVariables::VX);
        static constexpr auto VB  = static_cast<size_t>(Ieeet3InternalVariables::VB);

        static constexpr auto IR    = static_cast<size_t>(Ieeet3ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Ieeet3ExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(Ieeet3ExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Ieeet3ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Ieeet3ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Ieeet3ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Ieeet3ExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Ieeet3ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Ieeet3ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = IEEET3_MANIFEST;

        explicit Ieeet3(const ModelDataT& data);
        ~Ieeet3() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(120.0)};
        RealT Ta_{static_cast<RealT>(0.15)};
        RealT Vrmax_{static_cast<RealT>(1.2)};
        RealT Vrmin_{static_cast<RealT>(-1.2)};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};
        RealT Kp_{static_cast<RealT>(1.7)};
        RealT Ki_{static_cast<RealT>(1.7)};
        RealT VbMax_{static_cast<RealT>(6.0)};
        RealT Ke_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
