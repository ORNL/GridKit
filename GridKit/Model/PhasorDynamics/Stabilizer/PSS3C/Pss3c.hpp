/**
 * @file Pss3c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSS3C stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3C/Pss3cData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Stabilizer
    {
      /// Internal variables of a `Pss3c`.
      enum class Pss3cInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Filtered first input
        X2,  ///< \f$x_2\f$ Filtered second input
        X3,  ///< \f$x_3\f$ First input washout state
        X4,  ///< \f$x_4\f$ Second input washout state
        X5,  ///< \f$x_5\f$ Common washout state
        X6,  ///< \f$x_6\f$ First filter internal state
        X7,  ///< \f$x_7\f$ First filter output state
        X8,  ///< \f$x_8\f$ Second filter internal state
        X9,  ///< \f$x_9\f$ Second filter output state
        X10, ///< \f$x_{10}\f$ Filtered electrical power (system base)
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External signal variables of a `Pss3c`.
      enum class Pss3cExternalVariables : size_t
      {
        INPUT1, ///< \f$u_1\f$ First stabilizer input
        INPUT2, ///< \f$u_2\f$ Second stabilizer input
        PELEC,  ///< \f$P_\mathrm{e}\f$ Machine electrical power
      };

      /**
       * @brief IEEE PSS3C dual-input stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pss3c : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Pss3cData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pss3c, Pss3cData>;

      public:
        explicit Pss3c(const ModelDataT& data);
        ~Pss3c();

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

        RealT K1_{static_cast<RealT>(-0.3)};
        RealT T1_{static_cast<RealT>(0.012)};
        RealT Tw1_{static_cast<RealT>(0.3)};
        RealT K2_{static_cast<RealT>(15.0)};
        RealT T2_{static_cast<RealT>(0.012)};
        RealT Tw2_{static_cast<RealT>(0.3)};
        RealT Tw3_{static_cast<RealT>(0.6)};
        RealT A1_{static_cast<RealT>(0.359)};
        RealT A2_{static_cast<RealT>(0.586)};
        RealT A3_{static_cast<RealT>(0.429)};
        RealT A4_{static_cast<RealT>(0.564)};
        RealT A5_{static_cast<RealT>(0.001)};
        RealT A6_{ZERO<RealT>};
        RealT A7_{static_cast<RealT>(0.031)};
        RealT A8_{ZERO<RealT>};
        RealT Vstmax_{static_cast<RealT>(0.1)};
        RealT Vstmin_{static_cast<RealT>(-0.1)};
        RealT PSSActivation_{ZERO<RealT>};
        RealT PSSDeactivation_{ZERO<RealT>};
        RealT Tpgfilt_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT tw1_on_{ZERO<RealT>};
        RealT tw2_on_{ZERO<RealT>};
        RealT tw3_on_{ZERO<RealT>};
        RealT f12_on_{ZERO<RealT>};
        RealT f10_on_{ZERO<RealT>};
        RealT R12_{ZERO<RealT>};
        RealT R11_{ZERO<RealT>};
        RealT f22_on_{ZERO<RealT>};
        RealT f20_on_{ZERO<RealT>};
        RealT R22_{ZERO<RealT>};
        RealT R21_{ZERO<RealT>};
        RealT pss_on_{ZERO<RealT>};
        RealT Pon_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT input1_set_{ZERO<RealT>};
        ScalarT input2_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
