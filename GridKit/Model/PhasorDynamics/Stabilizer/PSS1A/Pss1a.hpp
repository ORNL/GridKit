/**
 * @file Pss1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS1A stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS1A/Pss1aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Pss1a`.
      enum class Pss1aInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Transducer state
        X2,  ///< \f$x_2\f$ Washout state
        X3,  ///< \f$x_3\f$ Notch filter internal state
        X4,  ///< \f$x_4\f$ Notch filter output state
        X5,  ///< \f$x_5\f$ First lead-lag state
        X6,  ///< \f$x_6\f$ Second lead-lag state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Pss1a`.
      enum class Pss1aExternalVariables : size_t
      {
        INPUT, ///< \f$u\f$ Stabilizer input
        VCT,   ///< \f$V_\mathrm{ct}\f$ Cutout signal
        VR,
        VI,
      };

      enum class Pss1aCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE PSS1A single-input stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pss1a : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Pss1aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss1a, Pss1aData>;

        static constexpr auto X1  = static_cast<size_t>(Pss1aInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Pss1aInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Pss1aInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Pss1aInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Pss1aInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Pss1aInternalVariables::X6);
        static constexpr auto VSS = static_cast<size_t>(Pss1aInternalVariables::VSS);

        static constexpr auto INPUT = static_cast<size_t>(Pss1aExternalVariables::INPUT);
        static constexpr auto VCT   = static_cast<size_t>(Pss1aExternalVariables::VCT);
        static constexpr auto VR    = static_cast<size_t>(Pss1aExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Pss1aExternalVariables::VI);

      public:
        static constexpr const auto& manifest = PSS1A_MANIFEST;

        explicit Pss1a(const ModelDataT& data);
        ~Pss1a() override;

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

        RealT output_{ZERO<RealT>};
        RealT input_{ZERO<RealT>};
        RealT vct_{ZERO<RealT>};
        RealT A1_{ZERO<RealT>};
        RealT A2_{ZERO<RealT>};
        RealT T1_{static_cast<RealT>(0.25)};
        RealT T2_{static_cast<RealT>(0.03)};
        RealT T3_{static_cast<RealT>(0.25)};
        RealT T4_{static_cast<RealT>(0.03)};
        RealT T5_{static_cast<RealT>(20.0)};
        RealT T6_{static_cast<RealT>(0.02)};
        RealT Ks_{static_cast<RealT>(10.0)};
        RealT Lsmax_{static_cast<RealT>(0.1)};
        RealT Lsmin_{static_cast<RealT>(-0.1)};
        RealT Vcu_{ZERO<RealT>};
        RealT Vcl_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT wo_on_{ZERO<RealT>};
        RealT f2_on_{ZERO<RealT>};
        RealT f0_on_{ZERO<RealT>};
        RealT R2_{ZERO<RealT>};
        RealT R1_{ZERO<RealT>};
        RealT cu_on_{ZERO<RealT>};
        RealT cl_on_{ZERO<RealT>};
        RealT vct_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
