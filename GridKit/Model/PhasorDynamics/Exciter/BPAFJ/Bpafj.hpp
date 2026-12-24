/**
 * @file Bpafj.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAFJ exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFJ/BpafjData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpafj`.
      enum class BpafjInternalVariables : size_t
      {
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        VC,  ///< \f$V_C\f$ Filtered compensated voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Bpafj`.
      enum class BpafjExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpafjCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type FJ WSCC type J excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpafj : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpafjData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpafj, BpafjData>;

        static constexpr auto VR  = static_cast<size_t>(BpafjInternalVariables::VR);
        static constexpr auto VC  = static_cast<size_t>(BpafjInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(BpafjInternalVariables::XLL);
        static constexpr auto XF  = static_cast<size_t>(BpafjInternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(BpafjInternalVariables::EV);
        static constexpr auto EFD = static_cast<size_t>(BpafjInternalVariables::EFD);

        static constexpr auto IR    = static_cast<size_t>(BpafjExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(BpafjExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(BpafjExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(BpafjExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpafjExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpafjExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpafjExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAFJ_MANIFEST;

        explicit Bpafj(const ModelDataT& data);
        ~Bpafj() override;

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
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Tc_{ONE<RealT>};
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(7.0)};
        RealT Vrmin_{static_cast<RealT>(-6.5)};
        RealT Efdmax_{static_cast<RealT>(6.43)};
        RealT Efdmin_{static_cast<RealT>(-6.0)};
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
