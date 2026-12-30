/**
 * @file Msc1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the MSC1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/MSC1/Msc1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Msc1`.
      enum class Msc1InternalVariables : size_t
      {
        X1, ///< \f$x_1\f$ Normalized timer 1
        X2, ///< \f$x_2\f$ Normalized timer 2
        X3, ///< \f$x_3\f$ Normalized timer 3
        X4, ///< \f$x_4\f$ Normalized timer 4
        X5, ///< \f$x_5\f$ Normalized lockout timer
        S,  ///< \f$s\f$ Connected state
      };

      /// External variables of a `Msc1`.
      enum class Msc1ExternalVariables : size_t
      {
        VR, ///< \f$V_r\f$ Terminal voltage, real component
        VI, ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      /// Coupling terms of a `Msc1`.
      enum class Msc1CouplingTerms : size_t
      {
        IR,      ///< \f$I_r\f$ Current into the bus, real component (system base)
        II,      ///< \f$I_i\f$ Current into the bus, imaginary component (system base)
        QBRANCH, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus
      };

      /**
       * @brief MSC1 is a mechanically switched capacitor.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Msc1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::in_service_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Msc1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Msc1, Msc1Data>;

        static constexpr auto X1 = static_cast<size_t>(Msc1InternalVariables::X1);
        static constexpr auto X2 = static_cast<size_t>(Msc1InternalVariables::X2);
        static constexpr auto X3 = static_cast<size_t>(Msc1InternalVariables::X3);
        static constexpr auto X4 = static_cast<size_t>(Msc1InternalVariables::X4);
        static constexpr auto X5 = static_cast<size_t>(Msc1InternalVariables::X5);
        static constexpr auto S  = static_cast<size_t>(Msc1InternalVariables::S);

        static constexpr auto VR = static_cast<size_t>(Msc1ExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(Msc1ExternalVariables::VI);

        static constexpr auto IR      = static_cast<size_t>(Msc1CouplingTerms::IR);
        static constexpr auto II      = static_cast<size_t>(Msc1CouplingTerms::II);
        static constexpr auto QBRANCH = static_cast<size_t>(Msc1CouplingTerms::QBRANCH);

      public:
        static constexpr const auto& manifest = MSC1_MANIFEST;

        explicit Msc1(const ModelDataT& data);
        ~Msc1() override;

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

        __attribute__((always_inline)) inline ScalarT beyond(ScalarT esq, RealT limit, RealT mask) const;
        __attribute__((always_inline)) inline ScalarT timer(ScalarT x, ScalarT p, RealT time) const;
        __attribute__((always_inline)) inline ScalarT either(ScalarT xa, ScalarT xb) const;
        __attribute__((always_inline)) inline ScalarT switched(ScalarT s, ScalarT b) const;

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT connected_{ZERO<RealT>};
        RealT Qnom_{static_cast<RealT>(50.0)};
        RealT Tin1_{static_cast<RealT>(30.0)};
        RealT Vmin1_{static_cast<RealT>(0.95)};
        RealT Tout1_{static_cast<RealT>(30.0)};
        RealT Vmax1_{static_cast<RealT>(1.05)};
        RealT Tin2_{ONE<RealT>};
        RealT Vmin2_{static_cast<RealT>(0.9)};
        RealT Tout2_{ONE<RealT>};
        RealT Vmax2_{static_cast<RealT>(1.1)};
        RealT Tlck_{static_cast<RealT>(300.0)};

        /// Derived from the parameters and the initial operating point
        RealT m1_{ZERO<RealT>};
        RealT m2_{ZERO<RealT>};
        RealT m3_{ZERO<RealT>};
        RealT m4_{ZERO<RealT>};
        RealT b_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
