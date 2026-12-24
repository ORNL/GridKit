/**
 * @file Pss6c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS6C stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS6C/Pss6cData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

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

      /// External signal variables of a `Pss6c`.
      enum class Pss6cExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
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
        using ModelDataT   = Pss6cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss6c, Pss6cData>;

      public:
        explicit Pss6c(const ModelDataT& data);
        ~Pss6c();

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

        /// Values of unattached signal inputs
        ScalarT omega_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
