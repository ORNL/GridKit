/**
 * @file Pss5c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS5C stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS5C/Pss5cData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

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

      /// External signal variables of a `Pss5c`.
      enum class Pss5cExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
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
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Pss5cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss5c, Pss5cData>;

      public:
        explicit Pss5c(const ModelDataT& data);
        ~Pss5c();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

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

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
