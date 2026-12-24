/**
 * @file Bpafk.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAFK exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFK/BpafkData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpafk`.
      enum class BpafkInternalVariables : size_t
      {
        VA,  ///< \f$V_A\f$ Voltage-regulator output
        VC,  ///< \f$V_C\f$ Filtered compensated voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,  ///< \f$x_F\f$ Rate feedback state
        VI,  ///< \f$VIMAG\f$ Limited voltage error
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Bpafk`.
      enum class BpafkExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpafkCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type FK WSCC type K (ST1) excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpafk : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpafkData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpafk, BpafkData>;

        static constexpr auto VA  = static_cast<size_t>(BpafkInternalVariables::VA);
        static constexpr auto VC  = static_cast<size_t>(BpafkInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(BpafkInternalVariables::XLL);
        static constexpr auto XF  = static_cast<size_t>(BpafkInternalVariables::XF);
        static constexpr auto VI  = static_cast<size_t>(BpafkInternalVariables::VI);
        static constexpr auto EFD = static_cast<size_t>(BpafkInternalVariables::EFD);

        static constexpr auto IR    = static_cast<size_t>(BpafkExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(BpafkExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(BpafkExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(BpafkExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpafkExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpafkExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpafkExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAFK_MANIFEST;

        explicit Bpafk(const ModelDataT& data);
        ~Bpafk() override;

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
        RealT Tr_{static_cast<RealT>(0.01)};
        RealT ViMax_{static_cast<RealT>(0.2)};
        RealT ViMin_{static_cast<RealT>(-0.2)};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Tc_{ONE<RealT>};
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(6.43)};
        RealT Vrmin_{static_cast<RealT>(-6.0)};
        RealT Kc_{static_cast<RealT>(0.038)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
