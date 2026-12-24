/**
 * @file Pvd1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PVD1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Pvd1`.
      enum class Pvd1InternalVariables : size_t
      {
        IQ,   ///< \f$I_q\f$ Reactive current (component base)
        IP,   ///< \f$I_p\f$ Active current (component base)
        FM,   ///< \f$f_M\f$ Filtered frequency
        VC,   ///< \f$V_\mathrm{comp}\f$ Compensated voltage
        IREM, ///< \f$I_\mathrm{rem}\f$ Remaining current on the other axis (component base)
        IPL,  ///< \f$I_p^{\lim}\f$ Limited active current (component base)
        IQL,  ///< \f$I_q^{\lim}\f$ Limited reactive current (component base)
        IQX,  ///< \f$I_q^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage management (component base)
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,  ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Pvd1`.
      enum class Pvd1ExternalVariables : size_t
      {
        FREQ,    ///< \f$f\f$ Bus frequency, absolute per unit
        FREQREF, ///< \f$f_\mathrm{ref}\f$ Frequency reference, absolute per unit
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
        PREF,    ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        VR,
        VI,
      };

      enum class Pvd1CouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Distributed photovoltaic system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pvd1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Pvd1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pvd1, Pvd1Data>;

        static constexpr auto IQ   = static_cast<size_t>(Pvd1InternalVariables::IQ);
        static constexpr auto IP   = static_cast<size_t>(Pvd1InternalVariables::IP);
        static constexpr auto FM   = static_cast<size_t>(Pvd1InternalVariables::FM);
        static constexpr auto VC   = static_cast<size_t>(Pvd1InternalVariables::VC);
        static constexpr auto IREM = static_cast<size_t>(Pvd1InternalVariables::IREM);
        static constexpr auto IPL  = static_cast<size_t>(Pvd1InternalVariables::IPL);
        static constexpr auto IQL  = static_cast<size_t>(Pvd1InternalVariables::IQL);
        static constexpr auto IQX  = static_cast<size_t>(Pvd1InternalVariables::IQX);
        static constexpr auto Y_IR = static_cast<size_t>(Pvd1InternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(Pvd1InternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(Pvd1InternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(Pvd1InternalVariables::QBR);

        static constexpr auto FREQ    = static_cast<size_t>(Pvd1ExternalVariables::FREQ);
        static constexpr auto FREQREF = static_cast<size_t>(Pvd1ExternalVariables::FREQREF);
        static constexpr auto PAUX    = static_cast<size_t>(Pvd1ExternalVariables::PAUX);
        static constexpr auto PREF    = static_cast<size_t>(Pvd1ExternalVariables::PREF);
        static constexpr auto QREF    = static_cast<size_t>(Pvd1ExternalVariables::QREF);
        static constexpr auto VR      = static_cast<size_t>(Pvd1ExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(Pvd1ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Pvd1CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Pvd1CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = PVD1_MANIFEST;

        explicit Pvd1(const ModelDataT& data);
        ~Pvd1() override;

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
        RealT freq_{ONE<RealT>};
        RealT freqref_{ONE<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  Pqflag_{false};
        RealT Xc_{ZERO<RealT>};
        RealT Qmx_{static_cast<RealT>(0.328)};
        RealT Qmn_{static_cast<RealT>(-0.328)};
        RealT V0_{static_cast<RealT>(0.9)};
        RealT V1_{static_cast<RealT>(1.1)};
        RealT Dqdv_{ZERO<RealT>};
        RealT fdbd_{static_cast<RealT>(-0.0006)};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Imax_{static_cast<RealT>(1.2)};
        RealT Vt0_{static_cast<RealT>(0.88)};
        RealT Vt1_{static_cast<RealT>(0.9)};
        RealT Vt2_{static_cast<RealT>(1.1)};
        RealT Vt3_{static_cast<RealT>(1.2)};
        RealT Vrflag_{ONE<RealT>};
        RealT Ft0_{static_cast<RealT>(0.9917)};
        RealT Ft1_{static_cast<RealT>(0.995)};
        RealT Ft2_{static_cast<RealT>(1.005)};
        RealT Ft3_{static_cast<RealT>(1.0083)};
        RealT Frflag_{ONE<RealT>};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT Tf_{static_cast<RealT>(0.05)};
        RealT Vtmax_{static_cast<RealT>(1.2)};
        RealT Lvpnt1_{static_cast<RealT>(0.8)};
        RealT lvpnt0_{static_cast<RealT>(0.4)};

        /// Derived from the parameters and the initial operating point
        RealT pprio_{ZERO<RealT>};
        RealT Vtmin_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
