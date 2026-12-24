/**
 * @file Wsccst.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WSCCST stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/WSCCST/WsccstData.hpp>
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
      /// Internal variables of a `Wsccst`.
      enum class WsccstInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Voltage transducer state
        X2,  ///< \f$x_2\f$ Filtered input signal
        X3,  ///< \f$x_3\f$ Washout state
        X4,  ///< \f$x_4\f$ First lead-lag state
        X5,  ///< \f$x_5\f$ Second lead-lag state
        X6,  ///< \f$x_6\f$ Third lead-lag state
        X7,  ///< \f$x_7\f$ Voltage boost lag state
        X8,  ///< \f$x_8\f$ Voltage boost washout state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External signal variables of a `Wsccst`.
      enum class WsccstExternalVariables : size_t
      {
        INPUT, ///< \f$u\f$ Stabilizer input
        BOOST, ///< \f$u_B\f$ Voltage boost switch position
      };

      /**
       * @brief WSCC power system stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wsccst : public Component<scalar_type, index_type>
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
        using ModelDataT   = WsccstData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wsccst, WsccstData>;

      public:
        explicit Wsccst(const ModelDataT& data);
        ~Wsccst();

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

        RealT Kqv_{ZERO<RealT>};
        RealT Tqv_{static_cast<RealT>(0.02)};
        RealT Kqs_{static_cast<RealT>(20.0)};
        RealT Tqs_{static_cast<RealT>(0.02)};
        RealT Tq_{static_cast<RealT>(10.0)};
        RealT Tq1_{static_cast<RealT>(0.025)};
        RealT Tpq1_{static_cast<RealT>(0.15)};
        RealT Tq2_{static_cast<RealT>(0.025)};
        RealT Tpq2_{static_cast<RealT>(0.15)};
        RealT Tq3_{ZERO<RealT>};
        RealT Tpq3_{ZERO<RealT>};
        RealT Vsmax_{static_cast<RealT>(0.1)};
        RealT Vcutoff_{ZERO<RealT>};
        RealT Vslow_{static_cast<RealT>(-0.1)};
        RealT Kboost_{ZERO<RealT>};
        bool  Sw1_{false};
        RealT Td1_{static_cast<RealT>(0.1)};
        RealT Td2_{static_cast<RealT>(10.0)};
        RealT Vtl_{static_cast<RealT>(0.1)};
        RealT Vk_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT tq_on_{ZERO<RealT>};
        RealT sw_on_{ZERO<RealT>};
        RealT tb_on_{ZERO<RealT>};
        RealT cut_on_{ZERO<RealT>};
        RealT Vto_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT input_set_{ZERO<RealT>};
        ScalarT boost_set_{ONE<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
