/**
 * @file Svcwsc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SVCWSC converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/SvcwscData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Svcwsc`.
      enum class SvcwscInternalVariables : size_t
      {
        X1,   ///< \f$x_1\f$ Voltage transducer state
        X2,   ///< \f$x_2\f$ First regulator state
        X3,   ///< \f$x_3\f$ Second regulator state
        X4,   ///< \f$x_4\f$ Firing control state (component base)
        X5,   ///< \f$x_5\f$ First stabilizer input lag state
        X6,   ///< \f$x_6\f$ First stabilizer lead-lag state
        X7,   ///< \f$x_7\f$ Second stabilizer input lag state
        X8,   ///< \f$x_8\f$ Second stabilizer lead-lag state
        X9,   ///< \f$x_9\f$ Washout state
        VERR, ///< \f$e_V\f$ Voltage error
        VSCS, ///< \f$V_\mathrm{scs}\f$ Stabilizer output
        BR,   ///< \f$B_R\f$ Regulator output (component base)
        BSVS, ///< \f$B_\mathrm{svs}\f$ Controlled susceptance (component base)
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Svcwsc`.
      enum class SvcwscExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ External stabilizer signal
        VSI1, ///< \f$V_\mathrm{SI1}\f$ First stabilizer input
        VSI2, ///< \f$V_\mathrm{SI2}\f$ Second stabilizer input
        VR,
        VI,
      };

      enum class SvcwscCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief WSCC static var compensator model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Svcwsc : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename SvcwscData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Svcwsc, SvcwscData>;

        static constexpr auto X1   = static_cast<size_t>(SvcwscInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(SvcwscInternalVariables::X2);
        static constexpr auto X3   = static_cast<size_t>(SvcwscInternalVariables::X3);
        static constexpr auto X4   = static_cast<size_t>(SvcwscInternalVariables::X4);
        static constexpr auto X5   = static_cast<size_t>(SvcwscInternalVariables::X5);
        static constexpr auto X6   = static_cast<size_t>(SvcwscInternalVariables::X6);
        static constexpr auto X7   = static_cast<size_t>(SvcwscInternalVariables::X7);
        static constexpr auto X8   = static_cast<size_t>(SvcwscInternalVariables::X8);
        static constexpr auto X9   = static_cast<size_t>(SvcwscInternalVariables::X9);
        static constexpr auto VERR = static_cast<size_t>(SvcwscInternalVariables::VERR);
        static constexpr auto VSCS = static_cast<size_t>(SvcwscInternalVariables::VSCS);
        static constexpr auto BR   = static_cast<size_t>(SvcwscInternalVariables::BR);
        static constexpr auto BSVS = static_cast<size_t>(SvcwscInternalVariables::BSVS);
        static constexpr auto Y_IR = static_cast<size_t>(SvcwscInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(SvcwscInternalVariables::II);
        static constexpr auto QBR  = static_cast<size_t>(SvcwscInternalVariables::QBR);

        static constexpr auto VREF = static_cast<size_t>(SvcwscExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(SvcwscExternalVariables::VS);
        static constexpr auto VSI1 = static_cast<size_t>(SvcwscExternalVariables::VSI1);
        static constexpr auto VSI2 = static_cast<size_t>(SvcwscExternalVariables::VSI2);
        static constexpr auto VR   = static_cast<size_t>(SvcwscExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(SvcwscExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(SvcwscCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(SvcwscCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = SVCWSC_MANIFEST;

        explicit Svcwsc(const ModelDataT& data);
        ~Svcwsc() override;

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
        RealT vs_{ZERO<RealT>};
        RealT vsi1_{ZERO<RealT>};
        RealT vsi2_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Ts1_{static_cast<RealT>(0.02)};
        RealT Vemax_{static_cast<RealT>(0.5)};
        RealT Vemin_{static_cast<RealT>(-0.5)};
        RealT Ts2_{ZERO<RealT>};
        RealT Ts3_{static_cast<RealT>(3.55)};
        RealT Ts4_{ZERO<RealT>};
        RealT Ts5_{ZERO<RealT>};
        RealT Ksvs_{static_cast<RealT>(150.0)};
        RealT Ksd_{ZERO<RealT>};
        RealT Bmax_{ONE<RealT>};
        RealT Bpmax_{ONE<RealT>};
        RealT Bpmin_{static_cast<RealT>(-0.5)};
        RealT Bmin_{static_cast<RealT>(-0.5)};
        RealT Ts6_{static_cast<RealT>(0.03)};
        RealT Dv_{ZERO<RealT>};
        RealT V1max_{static_cast<RealT>(0.5)};
        RealT V1min_{static_cast<RealT>(-0.5)};
        RealT V2max_{static_cast<RealT>(0.5)};
        RealT V2min_{static_cast<RealT>(-0.5)};
        RealT Xc_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Bshunt_{ZERO<RealT>};
        RealT Bias_{ZERO<RealT>};
        RealT Ks1_{ZERO<RealT>};
        RealT Ts7_{static_cast<RealT>(0.02)};
        RealT Ts8_{static_cast<RealT>(0.1)};
        RealT Ts9_{static_cast<RealT>(0.1)};
        RealT Ts13_{static_cast<RealT>(5.0)};
        RealT Ts14_{static_cast<RealT>(5.0)};
        RealT Ks3_{ONE<RealT>};
        RealT Vscsmax_{static_cast<RealT>(0.1)};
        RealT Ks2_{ZERO<RealT>};
        RealT Ts10_{static_cast<RealT>(0.02)};
        RealT Ts11_{static_cast<RealT>(0.1)};
        RealT Ts12_{static_cast<RealT>(0.1)};
        IdxT  b_{1};
        RealT V1vcl_{ZERO<RealT>};
        RealT V2vcl_{ZERO<RealT>};
        RealT Tdvcl_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT dvhi_{ZERO<RealT>};
        RealT dvlo_{ZERO<RealT>};
        RealT prop_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
