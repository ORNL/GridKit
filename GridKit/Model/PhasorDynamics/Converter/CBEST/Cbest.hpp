/**
 * @file Cbest.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CBEST converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CBEST/CbestData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Cbest`.
      enum class CbestInternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ First lead-lag state
        X2,    ///< \f$x_2\f$ Second lead-lag state
        IQ,    ///< \f$I_q\f$ Reactive current (component base)
        EOUT,  ///< \f$E_\mathrm{out}\f$ Energy taken from the battery during discharge (system base)
        EIN,   ///< \f$E_\mathrm{in}\f$ Energy stored in the battery during charge (system base)
        PAC,   ///< \f$P_\mathrm{ac}\f$ Limited active power (component base)
        IQMAX, ///< \f$I_q^{\max}\f$ Reactive-current limit (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Cbest`.
      enum class CbestExternalVariables : size_t
      {
        PREF, ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX, ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        VR,
        VI,
      };

      enum class CbestCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief EPRI battery energy storage model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Cbest : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename CbestData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Cbest, CbestData>;

        static constexpr auto X1    = static_cast<size_t>(CbestInternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(CbestInternalVariables::X2);
        static constexpr auto IQ    = static_cast<size_t>(CbestInternalVariables::IQ);
        static constexpr auto EOUT  = static_cast<size_t>(CbestInternalVariables::EOUT);
        static constexpr auto EIN   = static_cast<size_t>(CbestInternalVariables::EIN);
        static constexpr auto PAC   = static_cast<size_t>(CbestInternalVariables::PAC);
        static constexpr auto IQMAX = static_cast<size_t>(CbestInternalVariables::IQMAX);
        static constexpr auto Y_IR  = static_cast<size_t>(CbestInternalVariables::IR);
        static constexpr auto Y_II  = static_cast<size_t>(CbestInternalVariables::II);
        static constexpr auto PBR   = static_cast<size_t>(CbestInternalVariables::PBR);
        static constexpr auto QBR   = static_cast<size_t>(CbestInternalVariables::QBR);

        static constexpr auto PREF = static_cast<size_t>(CbestExternalVariables::PREF);
        static constexpr auto PAUX = static_cast<size_t>(CbestExternalVariables::PAUX);
        static constexpr auto VREF = static_cast<size_t>(CbestExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(CbestExternalVariables::VS);
        static constexpr auto VR   = static_cast<size_t>(CbestExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(CbestExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(CbestCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(CbestCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = CBEST_MANIFEST;

        explicit Cbest(const ModelDataT& data);
        ~Cbest() override;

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
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Pmax_{ONE<RealT>};
        RealT OutEff_{static_cast<RealT>(1.1)};
        RealT InEff_{static_cast<RealT>(0.9)};
        RealT Iacmaxpu_{static_cast<RealT>(1.2)};
        RealT Kavr_{static_cast<RealT>(25.0)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT T4_{static_cast<RealT>(0.1)};
        RealT Vmax_{static_cast<RealT>(0.2)};
        RealT Vmin_{static_cast<RealT>(-0.2)};
        RealT Droop_{static_cast<RealT>(0.03)};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
