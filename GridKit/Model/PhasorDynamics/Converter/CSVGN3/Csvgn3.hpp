/**
 * @file Csvgn3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CSVGN3 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN3/Csvgn3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Csvgn3`.
      enum class Csvgn3InternalVariables : size_t
      {
        X1,   ///< \f$x_1\f$ First regulator state
        X2,   ///< \f$x_2\f$ Second regulator state
        X3,   ///< \f$x_3\f$ Thyristor state (component base)
        B,    ///< \f$B\f$ Susceptance (component base)
        VERR, ///< \f$e_V\f$ Voltage error
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Csvgn3`.
      enum class Csvgn3ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        VR,
        VI,
      };

      enum class Csvgn3CouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Static shunt compensator model with voltage override.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Csvgn3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Csvgn3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Csvgn3, Csvgn3Data>;

        static constexpr auto X1   = static_cast<size_t>(Csvgn3InternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(Csvgn3InternalVariables::X2);
        static constexpr auto X3   = static_cast<size_t>(Csvgn3InternalVariables::X3);
        static constexpr auto B    = static_cast<size_t>(Csvgn3InternalVariables::B);
        static constexpr auto VERR = static_cast<size_t>(Csvgn3InternalVariables::VERR);
        static constexpr auto Y_IR = static_cast<size_t>(Csvgn3InternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(Csvgn3InternalVariables::II);
        static constexpr auto QBR  = static_cast<size_t>(Csvgn3InternalVariables::QBR);

        static constexpr auto VREF = static_cast<size_t>(Csvgn3ExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(Csvgn3ExternalVariables::VS);
        static constexpr auto VR   = static_cast<size_t>(Csvgn3ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Csvgn3ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Csvgn3CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Csvgn3CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = CSVGN3_MANIFEST;

        explicit Csvgn3(const ModelDataT& data);
        ~Csvgn3() override;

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
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K_{static_cast<RealT>(100.0)};
        RealT T1_{ZERO<RealT>};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(3.0)};
        RealT T4_{static_cast<RealT>(0.02)};
        RealT T5_{static_cast<RealT>(0.03)};
        RealT Rmin_{ZERO<RealT>};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
        RealT CBase_{static_cast<RealT>(50.0)};
        RealT Vov_{static_cast<RealT>(0.2)};

        /// Derived from the parameters and the initial operating point
        RealT Bc_{ZERO<RealT>};
        RealT rmin_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
