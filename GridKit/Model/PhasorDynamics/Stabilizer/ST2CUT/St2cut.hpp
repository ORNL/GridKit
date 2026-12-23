/**
 * @file St2cut.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST2CUT stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cutData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Stabilizer
    {
      /// Internal variables of a `St2cut`.
      enum class St2cutInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Filtered first input
        X2,  ///< \f$x_2\f$ Filtered second input
        X3,  ///< \f$x_3\f$ Washout state
        X4,  ///< \f$x_4\f$ First lead-lag state
        X5,  ///< \f$x_5\f$ Second lead-lag state
        X6,  ///< \f$x_6\f$ Third lead-lag state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External signal variables of a `St2cut`.
      enum class St2cutExternalVariables : size_t
      {
        INPUT1, ///< \f$u_1\f$ First stabilizer input
        INPUT2, ///< \f$u_2\f$ Second stabilizer input
      };

      /**
       * @brief Dual-input stabilizer model with a terminal-voltage cutout.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St2cut : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = St2cutData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St2cut, St2cutData>;

      public:
        explicit St2cut(const ModelDataT& data);
        ~St2cut();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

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
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT K1_{ONE<RealT>};
        RealT K2_{ZERO<RealT>};
        RealT T1_{static_cast<RealT>(0.02)};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T3_{static_cast<RealT>(10.0)};
        RealT T4_{static_cast<RealT>(10.0)};
        RealT T5_{static_cast<RealT>(0.1)};
        RealT T6_{static_cast<RealT>(0.02)};
        RealT T7_{static_cast<RealT>(0.1)};
        RealT T8_{static_cast<RealT>(0.02)};
        RealT T9_{ZERO<RealT>};
        RealT T10_{ZERO<RealT>};
        RealT Lsmax_{static_cast<RealT>(0.1)};
        RealT Lsmin_{static_cast<RealT>(-0.1)};
        RealT Vcu_{ZERO<RealT>};
        RealT Vcl_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT wo_on_{ZERO<RealT>};
        RealT KW_{ZERO<RealT>};
        RealT cu_on_{ZERO<RealT>};
        RealT cl_on_{ZERO<RealT>};
        RealT Vto_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT input1_set_{ZERO<RealT>};
        ScalarT input2_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
