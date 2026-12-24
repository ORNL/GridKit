/**
 * @file Bpafg.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAFG exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFG/BpafgData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpafg`.
      enum class BpafgInternalVariables : size_t
      {
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        VC,  ///< \f$V_C\f$ Filtered compensated voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        VI,  ///< \f$VIMAG\f$ Limited voltage error
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Bpafg`.
      enum class BpafgExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpafgCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type FG WSCC type G (AC4) excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpafg : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpafgData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpafg, BpafgData>;

        static constexpr auto VR  = static_cast<size_t>(BpafgInternalVariables::VR);
        static constexpr auto VC  = static_cast<size_t>(BpafgInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(BpafgInternalVariables::XLL);
        static constexpr auto VI  = static_cast<size_t>(BpafgInternalVariables::VI);
        static constexpr auto EFD = static_cast<size_t>(BpafgInternalVariables::EFD);

        static constexpr auto IR    = static_cast<size_t>(BpafgExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(BpafgExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(BpafgExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(BpafgExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpafgExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpafgExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpafgExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAFG_MANIFEST;

        explicit Bpafg(const ModelDataT& data);
        ~Bpafg() override;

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
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT ViMax_{static_cast<RealT>(10.0)};
        RealT ViMin_{static_cast<RealT>(-10.0)};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Tc_{ONE<RealT>};
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.015)};
        RealT Vrmax_{static_cast<RealT>(5.64)};
        RealT Vrmin_{static_cast<RealT>(-4.53)};
        RealT Kc_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
