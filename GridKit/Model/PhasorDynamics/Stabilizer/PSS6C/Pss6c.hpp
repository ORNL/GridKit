/**
 * @file Pss6c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS6C stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS6C/Pss6cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Pss6c`.
      enum class Pss6cInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Washout state
        X2,  ///< \f$x_2\f$ Power transducer state (component base)
        X3,  ///< \f$x_3\f$ Speed transducer state
        X4,  ///< \f$x_4\f$ Power lag state (component base)
        X5,  ///< \f$x_5\f$ Speed derivative state
        X6,  ///< \f$x_6\f$ First integrator of the canonical chain
        X7,  ///< \f$x_7\f$ Second integrator of the canonical chain
        X8,  ///< \f$x_8\f$ Third integrator of the canonical chain
        X9,  ///< \f$x_9\f$ Fourth integrator of the canonical chain
        X10, ///< \f$x_{10}\f$ Filtered electrical power (component base)
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Pss6c`.
      enum class Pss6cExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      enum class Pss6cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE PSS6C dual-input stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pss6c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Pss6cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss6c, Pss6cData>;

        static constexpr auto X1  = static_cast<size_t>(Pss6cInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Pss6cInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Pss6cInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Pss6cInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Pss6cInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Pss6cInternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(Pss6cInternalVariables::X7);
        static constexpr auto X8  = static_cast<size_t>(Pss6cInternalVariables::X8);
        static constexpr auto X9  = static_cast<size_t>(Pss6cInternalVariables::X9);
        static constexpr auto X10 = static_cast<size_t>(Pss6cInternalVariables::X10);
        static constexpr auto VSS = static_cast<size_t>(Pss6cInternalVariables::VSS);

        static constexpr auto OMEGA = static_cast<size_t>(Pss6cExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Pss6cExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = PSS6C_MANIFEST;

        explicit Pss6c(const ModelDataT& data);
        ~Pss6c() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Ks1_{ONE<RealT>};
        RealT T1_{static_cast<RealT>(0.02)};
        RealT T3_{static_cast<RealT>(0.2)};
        RealT Ks2_{ONE<RealT>};
        RealT Macc_{static_cast<RealT>(7.0)};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T4_{static_cast<RealT>(0.2)};
        RealT Td_{static_cast<RealT>(10.0)};
        RealT K0_{static_cast<RealT>(0.012)};
        RealT K1_{static_cast<RealT>(0.488)};
        RealT K2_{static_cast<RealT>(0.064)};
        RealT K3_{static_cast<RealT>(0.224)};
        RealT K4_{static_cast<RealT>(0.1)};
        RealT Ki3_{ONE<RealT>};
        RealT Ki4_{ONE<RealT>};
        RealT Ks_{ONE<RealT>};
        RealT Ti1_{static_cast<RealT>(0.076)};
        RealT Ti2_{static_cast<RealT>(0.086)};
        RealT Ti3_{static_cast<RealT>(1.068)};
        RealT Ti4_{static_cast<RealT>(1.913)};
        RealT Vsi1max_{static_cast<RealT>(2.0)};
        RealT Vsi1min_{static_cast<RealT>(-2.0)};
        RealT Vsi2max_{static_cast<RealT>(2.0)};
        RealT Vsi2min_{static_cast<RealT>(-2.0)};
        RealT VSTmax_{static_cast<RealT>(0.1)};
        RealT VSTmin_{static_cast<RealT>(-0.1)};
        RealT PSSActivation_{ZERO<RealT>};
        RealT PSSDeactivation_{ZERO<RealT>};
        RealT Tpgfilt_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT pss_on_{ZERO<RealT>};
        RealT Pon_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
