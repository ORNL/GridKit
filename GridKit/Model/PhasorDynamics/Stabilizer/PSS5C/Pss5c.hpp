/**
 * @file Pss5c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS5C stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS5C/Pss5cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Pss5c`.
      enum class Pss5cInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ High-band transducer lag state
        X2,  ///< \f$x_2\f$ High-band transducer internal state
        X3,  ///< \f$x_3\f$ High-band transducer output state
        X4,  ///< \f$x_4\f$ Speed transducer internal state
        X5,  ///< \f$x_5\f$ Speed transducer output state
        X6,  ///< \f$x_6\f$ Very low band first lead-lag state
        X7,  ///< \f$x_7\f$ Very low band second lead-lag state
        X8,  ///< \f$x_8\f$ Low band first lead-lag state
        X9,  ///< \f$x_9\f$ Low band second lead-lag state
        X10, ///< \f$x_{10}\f$ Intermediate band first lead-lag state
        X11, ///< \f$x_{11}\f$ Intermediate band second lead-lag state
        X12, ///< \f$x_{12}\f$ High band first lead-lag state
        X13, ///< \f$x_{13}\f$ High band second lead-lag state
        WLI, ///< \f$\Delta\omega_\mathrm{LI}\f$ Very low, low, and intermediate band input
        WH,  ///< \f$\Delta\omega_\mathrm{H}\f$ High band input
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Pss5c`.
      enum class Pss5cExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
      };

      enum class Pss5cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE PSS5C multi-band stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pss5c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Pss5cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss5c, Pss5cData>;

        static constexpr auto X1  = static_cast<size_t>(Pss5cInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Pss5cInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Pss5cInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(Pss5cInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(Pss5cInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(Pss5cInternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(Pss5cInternalVariables::X7);
        static constexpr auto X8  = static_cast<size_t>(Pss5cInternalVariables::X8);
        static constexpr auto X9  = static_cast<size_t>(Pss5cInternalVariables::X9);
        static constexpr auto X10 = static_cast<size_t>(Pss5cInternalVariables::X10);
        static constexpr auto X11 = static_cast<size_t>(Pss5cInternalVariables::X11);
        static constexpr auto X12 = static_cast<size_t>(Pss5cInternalVariables::X12);
        static constexpr auto X13 = static_cast<size_t>(Pss5cInternalVariables::X13);
        static constexpr auto WLI = static_cast<size_t>(Pss5cInternalVariables::WLI);
        static constexpr auto WH  = static_cast<size_t>(Pss5cInternalVariables::WH);
        static constexpr auto VSS = static_cast<size_t>(Pss5cInternalVariables::VSS);

        static constexpr auto OMEGA = static_cast<size_t>(Pss5cExternalVariables::OMEGA);

      public:
        static constexpr const auto& manifest = PSS5C_MANIFEST;

        explicit Pss5c(const ModelDataT& data);
        ~Pss5c() override;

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
        RealT KVL_{static_cast<RealT>(0.5)};
        RealT FVL_{static_cast<RealT>(0.01)};
        RealT VVVLmax_{static_cast<RealT>(0.05)};
        RealT VVVLmin_{static_cast<RealT>(-0.05)};
        RealT KL_{static_cast<RealT>(3.0)};
        RealT FL_{static_cast<RealT>(0.07)};
        RealT VLmax_{static_cast<RealT>(0.075)};
        RealT VLmin_{static_cast<RealT>(-0.075)};
        RealT KI_{static_cast<RealT>(20.0)};
        RealT FI_{static_cast<RealT>(0.7)};
        RealT VImax_{static_cast<RealT>(0.6)};
        RealT VImin_{static_cast<RealT>(-0.6)};
        RealT KH_{static_cast<RealT>(80.0)};
        RealT FH_{static_cast<RealT>(8.0)};
        RealT VHmax_{static_cast<RealT>(0.6)};
        RealT VHmin_{static_cast<RealT>(-0.6)};
        RealT k1_{static_cast<RealT>(5.736)};
        RealT k2_{static_cast<RealT>(6.883)};
        RealT k3_{static_cast<RealT>(8.26)};
        RealT Vstmax_{static_cast<RealT>(0.15)};
        RealT Vstmin_{static_cast<RealT>(-0.15)};

        /// Derived from the parameters and the initial operating point
        RealT ALI_{ZERO<RealT>};
        RealT BLI_{ZERO<RealT>};
        RealT DLI_{ZERO<RealT>};
        RealT TH_{ZERO<RealT>};
        RealT BH_{ZERO<RealT>};
        RealT GH_{ZERO<RealT>};
        RealT KF_{ZERO<RealT>};
        RealT TVL1_{ZERO<RealT>};
        RealT TVL2_{ZERO<RealT>};
        RealT TVL3_{ZERO<RealT>};
        RealT TL1_{ZERO<RealT>};
        RealT TL2_{ZERO<RealT>};
        RealT TL3_{ZERO<RealT>};
        RealT TI1_{ZERO<RealT>};
        RealT TI2_{ZERO<RealT>};
        RealT TI3_{ZERO<RealT>};
        RealT TH1_{ZERO<RealT>};
        RealT TH2_{ZERO<RealT>};
        RealT TH3_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
