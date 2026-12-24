/**
 * @file Pss7c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS7C stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS7C/Pss7cData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Stabilizer
    {
      /// Internal variables of a `Pss7c`.
      enum class Pss7cInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ First speed washout state
        X2,  ///< \f$x_2\f$ Speed transducer state
        X3,  ///< \f$x_3\f$ Power transducer state
        X4,  ///< \f$x_4\f$ Second speed washout state
        X5,  ///< \f$x_5\f$ First power washout state (component base)
        X6,  ///< \f$x_6\f$ First integrator of the canonical chain
        X7,  ///< \f$x_7\f$ Second integrator of the canonical chain
        X8,  ///< \f$x_8\f$ Third integrator of the canonical chain
        X9,  ///< \f$x_9\f$ Fourth integrator of the canonical chain
        X10, ///< \f$x_{10}\f$ Second power washout state (component base)
        X11, ///< \f$x_{11}\f$ Ramp-tracking filter state 1
        X12, ///< \f$x_{12}\f$ Ramp-tracking filter state 2
        X13, ///< \f$x_{13}\f$ Ramp-tracking filter state 3
        X14, ///< \f$x_{14}\f$ Ramp-tracking filter state 4
        X15, ///< \f$x_{15}\f$ Ramp-tracking filter state 5
        X16, ///< \f$x_{16}\f$ Ramp-tracking filter state 6
        X17, ///< \f$x_{17}\f$ Ramp-tracking filter state 7
        X18, ///< \f$x_{18}\f$ Ramp-tracking filter state 8
        X19, ///< \f$x_{19}\f$ Ramp-tracking filter state 9
        X20, ///< \f$x_{20}\f$ Ramp-tracking filter state 10
        X21, ///< \f$x_{21}\f$ Filtered electrical power (component base)
        VRT, ///< \f$V_\mathrm{RT}\f$ Ramp-tracking filter output
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External signal variables of a `Pss7c`.
      enum class Pss7cExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      /**
       * @brief IEEE PSS7C dual-input stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pss7c : public Component<scalar_type, index_type>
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
        using ModelDataT   = Pss7cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss7c, Pss7cData>;

      public:
        explicit Pss7c(const ModelDataT& data);
        ~Pss7c();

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

        /// Lead-to-lag ratio of a ramp-tracking filter stage.
        RealT rampRatio(IdxT stage) const;

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  M_{5};
        IdxT  N_{1};
        RealT Ks1_{static_cast<RealT>(20.0)};
        RealT Ks2_{ONE<RealT>};
        RealT Ks3_{ONE<RealT>};
        RealT T6_{ZERO<RealT>};
        RealT T7_{static_cast<RealT>(10.0)};
        RealT Tw1_{static_cast<RealT>(10.0)};
        RealT Tw2_{static_cast<RealT>(10.0)};
        RealT Tw3_{static_cast<RealT>(10.0)};
        RealT Tw4_{ZERO<RealT>};
        RealT T8_{static_cast<RealT>(0.5)};
        RealT T9_{static_cast<RealT>(0.1)};
        RealT K0_{static_cast<RealT>(36.0)};
        RealT K1_{static_cast<RealT>(6.0)};
        RealT K2_{ONE<RealT>};
        RealT K3_{ZERO<RealT>};
        RealT K4_{ZERO<RealT>};
        RealT Ki3_{ZERO<RealT>};
        RealT Ki4_{ZERO<RealT>};
        RealT Ti1_{static_cast<RealT>(0.0125)};
        RealT Ti2_{static_cast<RealT>(0.05)};
        RealT Ti3_{ONE<RealT>};
        RealT Ti4_{ONE<RealT>};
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
        RealT tw1_on_{ZERO<RealT>};
        RealT tw2_on_{ZERO<RealT>};
        RealT tw3_on_{ZERO<RealT>};
        RealT tw4_on_{ZERO<RealT>};
        RealT R1_{ZERO<RealT>};
        RealT R2_{ZERO<RealT>};
        RealT R3_{ZERO<RealT>};
        RealT R4_{ZERO<RealT>};
        RealT R5_{ZERO<RealT>};
        RealT R6_{ZERO<RealT>};
        RealT R7_{ZERO<RealT>};
        RealT R8_{ZERO<RealT>};
        RealT R9_{ZERO<RealT>};
        RealT R10_{ZERO<RealT>};
        RealT pss_on_{ZERO<RealT>};
        RealT Pon_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
