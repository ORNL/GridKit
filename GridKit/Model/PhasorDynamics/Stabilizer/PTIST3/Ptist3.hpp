/**
 * @file Ptist3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PTIST3 stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST3/Ptist3Data.hpp>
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
      /// Internal variables of a `Ptist3`.
      enum class Ptist3InternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Lagged internal voltage angle
        X2,  ///< \f$x_2\f$ Estimated speed deviation
        X3,  ///< \f$x_3\f$ Speed derivative state
        X4,  ///< \f$x_4\f$ Measured electrical power (component base)
        X5,  ///< \f$x_5\f$ Lagged electrical power (component base)
        X6,  ///< \f$x_6\f$ First lead-lag state
        X7,  ///< \f$x_7\f$ Second lead-lag state
        X8,  ///< \f$x_8\f$ Third lead-lag state
        X9,  ///< \f$x_9\f$ First filter internal state
        X10, ///< \f$x_{10}\f$ First filter output state
        X11, ///< \f$x_{11}\f$ Second filter internal state
        X12, ///< \f$x_{12}\f$ Second filter output state
        YC,  ///< \f$y\f$ Controller output
        VSS, ///< \f$V_\mathrm{ss}\f$ Stabilizer signal
      };

      /// External signal variables of a `Ptist3`.
      enum class Ptist3ExternalVariables : size_t
      {
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      /**
       * @brief PTI microprocessor-based stabilizer model with digital and analog output.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ptist3 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;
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
        using ModelDataT   = Ptist3Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ptist3, Ptist3Data>;

      public:
        explicit Ptist3(const ModelDataT& data);
        ~Ptist3();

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

        /// Deviation of the selected tap from unity.
        static __attribute__((always_inline)) inline ScalarT tap(ScalarT x);

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  ISW_{0};
        IdxT  NAV_{1};
        IdxT  NCL_{0};
        RealT DeltaTf_{static_cast<RealT>(0.025)};
        RealT DeltaTp_{static_cast<RealT>(0.0125)};
        RealT DeltaTc_{static_cast<RealT>(0.025)};
        RealT Xqp_{static_cast<RealT>(0.5)};
        RealT M_{static_cast<RealT>(7.0)};
        RealT Tp_{static_cast<RealT>(0.2)};
        RealT Tf_{static_cast<RealT>(0.2)};
        RealT K_{static_cast<RealT>(0.5)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.3)};
        RealT T3_{ZERO<RealT>};
        RealT T4_{ZERO<RealT>};
        RealT T5_{ZERO<RealT>};
        RealT T6_{ZERO<RealT>};
        RealT A0_{ONE<RealT>};
        RealT A1_{ZERO<RealT>};
        RealT A2_{ZERO<RealT>};
        RealT B0_{ONE<RealT>};
        RealT B1_{ZERO<RealT>};
        RealT B2_{ZERO<RealT>};
        RealT A3_{ONE<RealT>};
        RealT A4_{ZERO<RealT>};
        RealT A5_{ZERO<RealT>};
        RealT B3_{ONE<RealT>};
        RealT B4_{ZERO<RealT>};
        RealT B5_{ZERO<RealT>};
        RealT DL_{static_cast<RealT>(0.1)};
        RealT AL_{static_cast<RealT>(0.1)};
        RealT Pmin_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT an_on_{ZERO<RealT>};
        RealT pm_on_{ZERO<RealT>};
        RealT f12_on_{ZERO<RealT>};
        RealT f10_on_{ZERO<RealT>};
        RealT R12_{ZERO<RealT>};
        RealT R11_{ZERO<RealT>};
        RealT f22_on_{ZERO<RealT>};
        RealT f20_on_{ZERO<RealT>};
        RealT R22_{ZERO<RealT>};
        RealT R21_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT pelec_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
