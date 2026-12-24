/**
 * @file Bpaed.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAED exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAED/BpaedData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpaed`.
      enum class BpaedInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VA,  ///< \f$V_A\f$ Voltage-regulator amplifier output
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VX,  ///< \f$V_X\f$ Source voltage
        VB,  ///< \f$V_B\f$ Limited exciter input
      };

      /// External variables of a `Bpaed`.
      enum class BpaedExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpaedCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type ED SCPT excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpaed : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpaedData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpaed, BpaedData>;

        static constexpr auto EFD = static_cast<size_t>(BpaedInternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(BpaedInternalVariables::VC);
        static constexpr auto VA  = static_cast<size_t>(BpaedInternalVariables::VA);
        static constexpr auto VR  = static_cast<size_t>(BpaedInternalVariables::VR);
        static constexpr auto XF  = static_cast<size_t>(BpaedInternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(BpaedInternalVariables::EV);
        static constexpr auto VX  = static_cast<size_t>(BpaedInternalVariables::VX);
        static constexpr auto VB  = static_cast<size_t>(BpaedInternalVariables::VB);

        static constexpr auto IR    = static_cast<size_t>(BpaedExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(BpaedExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(BpaedExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(BpaedExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpaedExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpaedExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpaedExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAED_MANIFEST;

        explicit Bpaed(const ModelDataT& data);
        ~Bpaed() override;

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
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Ka_{static_cast<RealT>(120.0)};
        RealT Ta_{static_cast<RealT>(0.15)};
        RealT Ta1_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(1.2)};
        RealT Vrmin_{static_cast<RealT>(-1.2)};
        RealT Kp_{static_cast<RealT>(1.7)};
        RealT Ki_{static_cast<RealT>(1.7)};
        RealT VbMax_{static_cast<RealT>(6.0)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
