/**
 * @file Chsvct.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CHSVCT converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHSVCT/ChsvctData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Chsvct`.
      enum class ChsvctInternalVariables : size_t
      {
        X1,   ///< \f$x_1\f$ First voltage stabilization state
        X2,   ///< \f$x_2\f$ Second voltage stabilization state
        X3,   ///< \f$x_3\f$ Voltage regulator integrator (component base)
        X4,   ///< \f$x_4\f$ Firing delay state (component base)
        X5,   ///< \f$x_5\f$ Firing delay rate state (component base)
        X6,   ///< \f$x_6\f$ Supplemental modulation derivative state
        X7,   ///< \f$x_7\f$ Measurement delay state
        X8,   ///< \f$x_8\f$ Measurement delay rate state
        X9,   ///< \f$x_9\f$ First supplemental modulation state
        X10,  ///< \f$x_{10}\f$ Second supplemental modulation state
        BSVC, ///< \f$B_\mathrm{svc}\f$ Susceptance (component base)
        VF,   ///< \f$V_F\f$ Voltage stabilization output
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Chsvct`.
      enum class ChsvctExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        ISMF, ///< \f$I_\mathrm{SMF}\f$ Current of the monitored branch, not converted from system base
        VR,
        VI,
      };

      enum class ChsvctCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Static var system model with integral voltage control and supplemental modulation.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Chsvct : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename ChsvctData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Chsvct, ChsvctData>;

        static constexpr auto X1   = static_cast<size_t>(ChsvctInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(ChsvctInternalVariables::X2);
        static constexpr auto X3   = static_cast<size_t>(ChsvctInternalVariables::X3);
        static constexpr auto X4   = static_cast<size_t>(ChsvctInternalVariables::X4);
        static constexpr auto X5   = static_cast<size_t>(ChsvctInternalVariables::X5);
        static constexpr auto X6   = static_cast<size_t>(ChsvctInternalVariables::X6);
        static constexpr auto X7   = static_cast<size_t>(ChsvctInternalVariables::X7);
        static constexpr auto X8   = static_cast<size_t>(ChsvctInternalVariables::X8);
        static constexpr auto X9   = static_cast<size_t>(ChsvctInternalVariables::X9);
        static constexpr auto X10  = static_cast<size_t>(ChsvctInternalVariables::X10);
        static constexpr auto BSVC = static_cast<size_t>(ChsvctInternalVariables::BSVC);
        static constexpr auto VF   = static_cast<size_t>(ChsvctInternalVariables::VF);
        static constexpr auto Y_IR = static_cast<size_t>(ChsvctInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(ChsvctInternalVariables::II);
        static constexpr auto QBR  = static_cast<size_t>(ChsvctInternalVariables::QBR);

        static constexpr auto VREF = static_cast<size_t>(ChsvctExternalVariables::VREF);
        static constexpr auto ISMF = static_cast<size_t>(ChsvctExternalVariables::ISMF);
        static constexpr auto VR   = static_cast<size_t>(ChsvctExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(ChsvctExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(ChsvctCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(ChsvctCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = CHSVCT_MANIFEST;

        explicit Chsvct(const ModelDataT& data);
        ~Chsvct() override;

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
        RealT qbranch_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT ismf_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  Switch_{false};
        RealT Xc_{ZERO<RealT>};
        RealT V1_{ZERO<RealT>};
        RealT V2_{ZERO<RealT>};
        RealT Td2_{ZERO<RealT>};
        RealT T1_{ZERO<RealT>};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T3_{static_cast<RealT>(0.05)};
        RealT T4_{static_cast<RealT>(0.05)};
        RealT K_{static_cast<RealT>(50.0)};
        RealT Bfmax_{ONE<RealT>};
        RealT Bfmin_{static_cast<RealT>(-0.5)};
        RealT Td1_{static_cast<RealT>(0.01)};
        RealT Bmax_{ONE<RealT>};
        RealT Bmin_{static_cast<RealT>(-0.5)};
        RealT Km_{static_cast<RealT>(0.1)};
        RealT Tw_{ONE<RealT>};
        RealT Td3_{static_cast<RealT>(0.01)};
        RealT Tm1_{static_cast<RealT>(0.1)};
        RealT Tm2_{static_cast<RealT>(0.1)};
        RealT Tm3_{static_cast<RealT>(0.1)};
        RealT Tm4_{static_cast<RealT>(0.1)};
        RealT Vsmax_{static_cast<RealT>(0.1)};
        RealT Vsmin_{static_cast<RealT>(-0.1)};

        /// Derived from the parameters and the initial operating point
        RealT mod_on_{ZERO<RealT>};
        RealT pade0_{ZERO<RealT>};
        RealT pade1_{ZERO<RealT>};
        RealT clamp_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
