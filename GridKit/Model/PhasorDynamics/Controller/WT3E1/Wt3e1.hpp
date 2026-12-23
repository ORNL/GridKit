/**
 * @file Wt3e1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT3E1 electrical-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1Data.hpp>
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
      /// Internal variables of a `Wt3e1`.
      enum class Wt3e1InternalVariables : size_t
      {
        VQ,    ///< \f$V_Q\f$ Terminal voltage reference
        EQ,    ///< \f$E_q\f$ Terminal voltage control integrator
        XPV,   ///< \f$x_\mathrm{PV}\f$ Voltage regulator proportional path (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XIV,   ///< \f$x_\mathrm{IV}\f$ Voltage regulator integrator (component base)
        QORD,  ///< \f$Q_\mathrm{ord}\f$ Plant reactive power order (component base)
        PM,    ///< \f$P_M\f$ Filtered electrical power (component base)
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference
        XT,    ///< \f$x_T\f$ Torque regulator integrator
        PO,    ///< \f$P_\mathrm{o}\f$ Active-power order state
        QCMD,  ///< \f$Q_\mathrm{cmd}\f$ Limited reactive power command (component base)
        EQCMD, ///< \f$E_q^\mathrm{cmd}\f$ Internal voltage command
        PORD,  ///< \f$P_\mathrm{ord}\f$ Active-power order (system base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
      };

      /// External signal variables of a `Wt3e1`.
      enum class Wt3e1ExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        QELEC,  ///< \f$Q_\mathrm{e}\f$ Reactive power of the generator on system base
        OMEGAG, ///< \f$\omega_g\f$ Generator speed, absolute per unit
        VREF,   ///< \f$V_\mathrm{ref}\f$ Plant voltage reference
        QREF,   ///< \f$Q_\mathrm{ref}\f$ Reactive power reference on system base
        PFAREF, ///< \f$\phi_\mathrm{ref}\f$ Power factor angle reference
      };

      /**
       * @brief Type 3 wind-turbine electrical controller.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt3e1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Wt3e1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt3e1, Wt3e1Data>;

      public:
        explicit Wt3e1(const ModelDataT& data);
        ~Wt3e1();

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

        /// Speed reference of the power-speed curve.
        __attribute__((always_inline)) inline ScalarT speedCurve(ScalarT power) const;

        /// Invert the smooth clamp strictly inside its limits.
        RealT inverseClamp(RealT value, RealT lower, RealT upper) const;

        /// Invert the smooth ramp on its positive range.
        RealT inverseRamp(RealT value) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        RealT Prated_{ZERO<RealT>};
        IdxT  varflg_{1};
        IdxT  vltflg_{1};
        RealT Tfv_{static_cast<RealT>(0.15)};
        RealT Kpv_{static_cast<RealT>(18.0)};
        RealT Kiv_{static_cast<RealT>(5.0)};
        RealT Tfp_{static_cast<RealT>(0.05)};
        RealT Kpp_{static_cast<RealT>(3.0)};
        RealT Kip_{static_cast<RealT>(0.6)};
        RealT Pmax_{static_cast<RealT>(1.12)};
        RealT Pmin_{static_cast<RealT>(0.1)};
        RealT Qmax_{static_cast<RealT>(0.296)};
        RealT Qmin_{static_cast<RealT>(-0.436)};
        RealT Ipmax_{static_cast<RealT>(1.1)};
        RealT Tr_{static_cast<RealT>(0.05)};
        RealT RPMax_{static_cast<RealT>(0.45)};
        RealT RPMin_{static_cast<RealT>(-0.45)};
        RealT Tpwr_{static_cast<RealT>(5.0)};
        RealT Kqi_{static_cast<RealT>(0.05)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Vmax_{static_cast<RealT>(1.2)};
        RealT Kqv_{static_cast<RealT>(40.0)};
        RealT XIqmin_{static_cast<RealT>(-0.5)};
        RealT XIqmax_{static_cast<RealT>(0.4)};
        RealT Tv_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Fn_{ONE<RealT>};
        RealT Wpmin_{static_cast<RealT>(0.69)};
        RealT WP20_{static_cast<RealT>(0.78)};
        RealT WP40_{static_cast<RealT>(0.98)};
        RealT WP60_{static_cast<RealT>(1.12)};
        RealT PWP_{static_cast<RealT>(0.74)};
        RealT WP100_{static_cast<RealT>(1.2)};

        /// Derived from the parameters and the initial operating point
        RealT rating_{ZERO<RealT>};
        RealT qset_on_{ZERO<RealT>};
        RealT plant_on_{ZERO<RealT>};
        RealT pf_on_{ZERO<RealT>};
        RealT volt_on_{ZERO<RealT>};
        RealT offset_on_{ZERO<RealT>};
        RealT P20_{ZERO<RealT>};
        RealT P40_{ZERO<RealT>};
        RealT P60_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT qelec_set_{ZERO<RealT>};
        ScalarT omegag_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};
        ScalarT pfaref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
