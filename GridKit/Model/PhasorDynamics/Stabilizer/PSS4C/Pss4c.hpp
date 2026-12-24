/**
 * @file Pss4c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS4C stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS4C/Pss4cData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Stabilizer
    {
      /// Internal variables of a `Pss4c`.
      enum class Pss4cInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Power path lag state
        X2,  ///< \f$x_2\f$ Low band first branch lead-lag state 1
        X3,  ///< \f$x_3\f$ Low band first branch lead-lag state 2
        X4,  ///< \f$x_4\f$ Low band first branch lead-lag state 3
        X5,  ///< \f$x_5\f$ Low band second branch lead-lag state 1
        X6,  ///< \f$x_6\f$ Low band second branch lead-lag state 2
        X7,  ///< \f$x_7\f$ Low band second branch lead-lag state 3
        X8,  ///< \f$x_8\f$ Intermediate band first branch lead-lag state 1
        X9,  ///< \f$x_9\f$ Intermediate band first branch lead-lag state 2
        X10, ///< \f$x_{10}\f$ Intermediate band first branch lead-lag state 3
        X11, ///< \f$x_{11}\f$ Intermediate band second branch lead-lag state 1
        X12, ///< \f$x_{12}\f$ Intermediate band second branch lead-lag state 2
        X13, ///< \f$x_{13}\f$ Intermediate band second branch lead-lag state 3
        X14, ///< \f$x_{14}\f$ High band first branch lead-lag state 1
        X15, ///< \f$x_{15}\f$ High band first branch lead-lag state 2
        X16, ///< \f$x_{16}\f$ High band first branch lead-lag state 3
        X17, ///< \f$x_{17}\f$ High band second branch lead-lag state 1
        X18, ///< \f$x_{18}\f$ High band second branch lead-lag state 2
        X19, ///< \f$x_{19}\f$ High band second branch lead-lag state 3
        X20, ///< \f$x_{20}\f$ Speed transducer rate
        X21, ///< \f$x_{21}\f$ Speed transducer state
        X22, ///< \f$x_{22}\f$ First low-band notch internal state
        X23, ///< \f$x_{23}\f$ First low-band notch component
        X24, ///< \f$x_{24}\f$ Second low-band notch internal state
        X25, ///< \f$x_{25}\f$ Second low-band notch component
        X26, ///< \f$x_{26}\f$ Power transducer rate (component base)
        X27, ///< \f$x_{27}\f$ Power transducer state (component base)
        X28, ///< \f$x_{28}\f$ First high-band notch internal state
        X29, ///< \f$x_{29}\f$ First high-band notch component
        X30, ///< \f$x_{30}\f$ Second high-band notch internal state
        X31, ///< \f$x_{31}\f$ Second high-band notch component
        X32, ///< \f$x_{32}\f$ Power transducer lag state (component base)
        X33, ///< \f$x_{33}\f$ Very low band first branch lead-lag state 1
        X34, ///< \f$x_{34}\f$ Very low band first branch lead-lag state 2
        X35, ///< \f$x_{35}\f$ Very low band first branch lead-lag state 3
        X36, ///< \f$x_{36}\f$ Very low band second branch lead-lag state 1
        X37, ///< \f$x_{37}\f$ Very low band second branch lead-lag state 2
        X38, ///< \f$x_{38}\f$ Very low band second branch lead-lag state 3
        WLI, ///< \f$\Delta\omega_\mathrm{LI}\f$ Low and intermediate band input
        WH,  ///< \f$\Delta\omega_\mathrm{H}\f$ High band input
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External signal variables of a `Pss4c`.
      enum class Pss4cExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      /**
       * @brief IEEE PSS4C multi-band stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pss4c : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Pss4cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss4c, Pss4cData>;

      public:
        explicit Pss4c(const ModelDataT& data);
        ~Pss4c();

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

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT CLI_{ZERO<RealT>};
        RealT DLI_{static_cast<RealT>(0.001759)};
        RealT ALI_{static_cast<RealT>(0.00012739)};
        RealT BLI_{static_cast<RealT>(0.017823)};
        RealT BWLI1_{ZERO<RealT>};
        RealT WLI1_{ZERO<RealT>};
        RealT BWLI2_{ZERO<RealT>};
        RealT WLI2_{ZERO<RealT>};
        RealT TH_{ONE<RealT>};
        RealT AH_{ONE<RealT>};
        RealT BH_{static_cast<RealT>(81.0)};
        RealT H_{static_cast<RealT>(3.5)};
        RealT BWH1_{ZERO<RealT>};
        RealT WH1_{ZERO<RealT>};
        RealT BWH2_{ZERO<RealT>};
        RealT WH2_{ZERO<RealT>};
        RealT KL1_{static_cast<RealT>(66.0)};
        RealT KL11_{ONE<RealT>};
        RealT TL1_{static_cast<RealT>(1.73)};
        RealT TL2_{static_cast<RealT>(2.075)};
        RealT TL3_{ZERO<RealT>};
        RealT TL4_{ZERO<RealT>};
        RealT TL5_{ZERO<RealT>};
        RealT TL6_{ZERO<RealT>};
        RealT KL2_{static_cast<RealT>(66.0)};
        RealT KL17_{ONE<RealT>};
        RealT TL7_{static_cast<RealT>(2.075)};
        RealT TL8_{static_cast<RealT>(2.491)};
        RealT TL9_{ZERO<RealT>};
        RealT TL10_{ZERO<RealT>};
        RealT TL11_{ZERO<RealT>};
        RealT TL12_{ZERO<RealT>};
        RealT KL_{static_cast<RealT>(7.5)};
        RealT VLmax_{static_cast<RealT>(0.075)};
        RealT VLmin_{static_cast<RealT>(-0.075)};
        RealT KI1_{static_cast<RealT>(66.0)};
        RealT KI11_{ONE<RealT>};
        RealT TI1_{static_cast<RealT>(0.173)};
        RealT TI2_{static_cast<RealT>(0.2075)};
        RealT TI3_{ZERO<RealT>};
        RealT TI4_{ZERO<RealT>};
        RealT TI5_{ZERO<RealT>};
        RealT TI6_{ZERO<RealT>};
        RealT KI2_{static_cast<RealT>(66.0)};
        RealT KI17_{ONE<RealT>};
        RealT TI7_{static_cast<RealT>(0.2075)};
        RealT TI8_{static_cast<RealT>(0.2491)};
        RealT TI9_{ZERO<RealT>};
        RealT TI10_{ZERO<RealT>};
        RealT TI11_{ZERO<RealT>};
        RealT TI12_{ZERO<RealT>};
        RealT KI_{static_cast<RealT>(30.0)};
        RealT VImax_{static_cast<RealT>(0.6)};
        RealT VImin_{static_cast<RealT>(-0.6)};
        RealT KH1_{static_cast<RealT>(66.0)};
        RealT KH11_{ONE<RealT>};
        RealT TH1_{static_cast<RealT>(0.01513)};
        RealT TH2_{static_cast<RealT>(0.01816)};
        RealT TH3_{ZERO<RealT>};
        RealT TH4_{ZERO<RealT>};
        RealT TH5_{ZERO<RealT>};
        RealT TH6_{ZERO<RealT>};
        RealT KH2_{static_cast<RealT>(66.0)};
        RealT KH17_{ONE<RealT>};
        RealT TH7_{static_cast<RealT>(0.01816)};
        RealT TH8_{static_cast<RealT>(0.02179)};
        RealT TH9_{ZERO<RealT>};
        RealT TH10_{ZERO<RealT>};
        RealT TH11_{ZERO<RealT>};
        RealT TH12_{ZERO<RealT>};
        RealT KH_{static_cast<RealT>(120.0)};
        RealT VHmax_{static_cast<RealT>(0.6)};
        RealT VHmin_{static_cast<RealT>(-0.6)};
        RealT VSTmax_{static_cast<RealT>(0.15)};
        RealT VSTmin_{static_cast<RealT>(-0.15)};
        RealT KVL1_{static_cast<RealT>(66.0)};
        RealT KVL11_{ONE<RealT>};
        RealT TVL1_{static_cast<RealT>(12.1)};
        RealT TVL2_{static_cast<RealT>(14.53)};
        RealT TVL3_{ZERO<RealT>};
        RealT TVL4_{ZERO<RealT>};
        RealT TVL5_{ZERO<RealT>};
        RealT TVL6_{ZERO<RealT>};
        RealT KVL2_{static_cast<RealT>(66.0)};
        RealT KVL17_{ONE<RealT>};
        RealT TVL7_{static_cast<RealT>(14.53)};
        RealT TVL8_{static_cast<RealT>(17.43)};
        RealT TVL9_{ZERO<RealT>};
        RealT TVL10_{ZERO<RealT>};
        RealT TVL11_{ZERO<RealT>};
        RealT TVL12_{ZERO<RealT>};
        RealT KVL_{static_cast<RealT>(0.5)};
        RealT VVLmax_{static_cast<RealT>(0.05)};
        RealT VVLmin_{static_cast<RealT>(-0.05)};

        /// Derived from the parameters and the initial operating point
        RealT GH_{ZERO<RealT>};
        RealT li1_on_{ZERO<RealT>};
        RealT li2_on_{ZERO<RealT>};
        RealT h1_on_{ZERO<RealT>};
        RealT h2_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
