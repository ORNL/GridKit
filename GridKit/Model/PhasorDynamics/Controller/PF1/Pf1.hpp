/**
 * @file Pf1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PF1 power factor controller model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF1/Pf1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    class BusBase;

    template <typename scalar_type, typename index_type>
    class SignalNode;

    namespace Controller
    {
      /// Internal variables of a `Pf1`.
      enum class Pf1InternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Exciter voltage reference
        PT,   ///< \f$P_T\f$ Machine active power (component base)
        QT,   ///< \f$Q_T\f$ Machine reactive power (component base)
      };

      /// External signal variables of a `Pf1`.
      enum class Pf1ExternalVariables : size_t
      {
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter output
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter output
        VSCL,  ///< \f$V_\mathrm{scl}\f$ Stator current limiter output
        PFREF, ///< \f$\mathrm{PF}^\mathrm{ref}\f$ Normalized power factor reference
      };

      /**
       * @brief IEEE type 1 power factor controller model with a voltage adjuster.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pf1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Pf1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pf1, Pf1Data>;

      public:
        explicit Pf1(const ModelDataT& data);
        ~Pf1();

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

        RealT mva_{static_cast<RealT>(100.0)};
        bool  VADJF_{true};
        RealT Tslew_{static_cast<RealT>(300.0)};
        RealT VREFmax_{static_cast<RealT>(1.1)};
        RealT VREFmin_{static_cast<RealT>(0.9)};
        RealT Ton_{ZERO<RealT>};
        RealT Toff_{ZERO<RealT>};
        RealT VITmin_{static_cast<RealT>(0.1)};
        RealT VVTmin_{static_cast<RealT>(0.95)};
        RealT VVTmax_{static_cast<RealT>(1.05)};
        RealT VPFC_BW_{static_cast<RealT>(0.02)};
        RealT TPFC_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT it_on_{ZERO<RealT>};
        RealT GI_{ZERO<RealT>};
        RealT EPSLIM_{ZERO<RealT>};
        RealT Smin_{ZERO<RealT>};
        RealT Vua_{ZERO<RealT>};
        RealT Voa_{ZERO<RealT>};
        RealT Vsi_{ZERO<RealT>};
        RealT KN_{ZERO<RealT>};
        RealT KS_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};
        RealT vscl_on_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT ir_set_{ZERO<RealT>};
        ScalarT ii_set_{ZERO<RealT>};
        ScalarT vuel_set_{ZERO<RealT>};
        ScalarT voel_set_{ZERO<RealT>};
        ScalarT vscl_set_{ZERO<RealT>};
        ScalarT pfref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
