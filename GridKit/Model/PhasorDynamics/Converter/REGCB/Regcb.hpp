/**
 * @file Regcb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REGCB converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/RegcbData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Regcb`.
      enum class RegcbInternalVariables : size_t
      {
        IQ,  ///< \f$I_Q\f$ Reactive current (component base)
        XP,  ///< \f$x_P\f$ Rate-limited active current or power (component base)
        VM,  ///< \f$V_M\f$ Filtered terminal voltage
        EQ,  ///< \f$E_q\f$ Source voltage, quadrature component
        ED,  ///< \f$E_d\f$ Source voltage, direct component
        ITD, ///< \f$I_{td}\f$ Unlimited terminal current, direct component (component base)
        ITQ, ///< \f$I_{tq}\f$ Unlimited terminal current, quadrature component (component base)
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Regcb`.
      enum class RegcbExternalVariables : size_t
      {
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on system base
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command on system base
        VR,
        VI,
      };

      enum class RegcbCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Generator/converter model with a voltage-source interface.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Regcb : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename RegcbData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Regcb, RegcbData>;

        static constexpr auto IQ   = static_cast<size_t>(RegcbInternalVariables::IQ);
        static constexpr auto XP   = static_cast<size_t>(RegcbInternalVariables::XP);
        static constexpr auto VM   = static_cast<size_t>(RegcbInternalVariables::VM);
        static constexpr auto EQ   = static_cast<size_t>(RegcbInternalVariables::EQ);
        static constexpr auto ED   = static_cast<size_t>(RegcbInternalVariables::ED);
        static constexpr auto ITD  = static_cast<size_t>(RegcbInternalVariables::ITD);
        static constexpr auto ITQ  = static_cast<size_t>(RegcbInternalVariables::ITQ);
        static constexpr auto Y_IR = static_cast<size_t>(RegcbInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(RegcbInternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(RegcbInternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(RegcbInternalVariables::QBR);

        static constexpr auto IPCMD = static_cast<size_t>(RegcbExternalVariables::IPCMD);
        static constexpr auto IQCMD = static_cast<size_t>(RegcbExternalVariables::IQCMD);
        static constexpr auto VR    = static_cast<size_t>(RegcbExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(RegcbExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(RegcbCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(RegcbCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = REGCB_MANIFEST;

        explicit Regcb(const ModelDataT& data);
        ~Regcb() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        void scatter() override final;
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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT iqcmd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tfltr_{static_cast<RealT>(0.02)};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT Te_{static_cast<RealT>(0.01)};
        RealT rrpwr_{static_cast<RealT>(10.0)};
        RealT Re_{ZERO<RealT>};
        RealT Xe_{static_cast<RealT>(0.15)};
        RealT Iqrmax_{static_cast<RealT>(20.0)};
        RealT Iqrmin_{static_cast<RealT>(-20.0)};
        bool  Rateflag_{false};
        RealT Imax_{static_cast<RealT>(1.3)};
        bool  DQFlag_{false};

        /// Derived from the parameters and the initial operating point
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};
        RealT Vmmin_{ZERO<RealT>};
        RealT rate_on_{ZERO<RealT>};
        RealT dprio_{ZERO<RealT>};
        RealT rqmax_on_{ZERO<RealT>};
        RealT rqmin_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
