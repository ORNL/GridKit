/**
 * @file Dgpv.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DGPV converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DGPV/DgpvData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Dgpv`.
      enum class DgpvInternalVariables : size_t
      {
        CUT, ///< \f$F\f$ Connected fraction
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Dgpv`.
      enum class DgpvExternalVariables : size_t
      {
        FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
        PREF, ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        VR,
        VI,
      };

      enum class DgpvCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Distributed photovoltaic generation model without control states.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Dgpv : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename DgpvData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Dgpv, DgpvData>;

        static constexpr auto CUT  = static_cast<size_t>(DgpvInternalVariables::CUT);
        static constexpr auto Y_IR = static_cast<size_t>(DgpvInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(DgpvInternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(DgpvInternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(DgpvInternalVariables::QBR);

        static constexpr auto FREQ = static_cast<size_t>(DgpvExternalVariables::FREQ);
        static constexpr auto PREF = static_cast<size_t>(DgpvExternalVariables::PREF);
        static constexpr auto QREF = static_cast<size_t>(DgpvExternalVariables::QREF);
        static constexpr auto VR   = static_cast<size_t>(DgpvExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(DgpvExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(DgpvCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(DgpvCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = DGPV_MANIFEST;

        explicit Dgpv(const ModelDataT& data);
        ~Dgpv() override;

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
        RealT pref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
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

        /// Derived from the parameters and the initial operating point
        RealT Vtmin_{ZERO<RealT>};
        RealT Tcut_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
