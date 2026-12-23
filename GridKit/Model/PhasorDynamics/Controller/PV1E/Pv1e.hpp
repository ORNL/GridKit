/**
 * @file Pv1e.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PV1E electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1eData.hpp>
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
      /// Internal variables of a `Pv1e`.
      enum class Pv1eInternalVariables : size_t
      {
        VQ,    ///< \f$V_\mathrm{ref}\f$ Voltage reference of the reactive-power control
        IQ,    ///< \f$I_q\f$ Reactive-current integrator (component base)
        XP,    ///< \f$x_P\f$ Regulator proportional path (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XI,    ///< \f$x_I\f$ Regulator integrator (component base)
        QORD,  ///< \f$Q_\mathrm{ord}\f$ Plant reactive-power order (component base)
        PM,    ///< \f$P_M\f$ Filtered active power (component base)
        VQD,   ///< \f$V_\mathrm{qd}\f$ Reactive-power droop
        VERR,  ///< \f$e_V\f$ Limited voltage error
        QCMD,  ///< \f$Q^\mathrm{cmd}\f$ Reactive-power command (component base)
        IREM,  ///< \f$I_\mathrm{rem}\f$ Remaining current on the other axis (component base)
        IQMX,  ///< \f$I_q^{\max}\f$ Maximum reactive current (component base)
        IPMX,  ///< \f$I_p^{\max}\f$ Maximum active current (component base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command (system base)
      };

      /// External signal variables of a `Pv1e`.
      enum class Pv1eExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Active power of the converter on system base
        QGEN,   ///< \f$Q^\mathrm{gen}\f$ Reactive power of the converter on system base
        VREF,   ///< \f$V_\mathrm{rfq}\f$ Plant voltage reference
        QREF,   ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        PFAREF, ///< \f$\phi^\mathrm{ref}\f$ Power-factor angle reference
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      /**
       * @brief Photovoltaic converter electrical-control model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pv1e : public Component<scalar_type, index_type>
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
        using ModelDataT   = Pv1eData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pv1e, Pv1eData>;

      public:
        explicit Pv1e(const ModelDataT& data);
        ~Pv1e();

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
        IdxT  varflg_{1};
        RealT Kqi_{static_cast<RealT>(0.1)};
        RealT Kvi_{static_cast<RealT>(40.0)};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Qmax_{static_cast<RealT>(0.436)};
        RealT Qmin_{static_cast<RealT>(-0.436)};
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Tc_{static_cast<RealT>(0.15)};
        RealT Kpv_{static_cast<RealT>(18.0)};
        RealT Kiv_{static_cast<RealT>(5.0)};
        bool  pfaflg_{false};
        RealT Fn_{ONE<RealT>};
        RealT Tv_{static_cast<RealT>(0.05)};
        RealT Tpwr_{static_cast<RealT>(0.05)};
        RealT Iphl_{static_cast<RealT>(1.11)};
        RealT Iqhl_{static_cast<RealT>(1.11)};
        bool  Pqflag_{false};
        RealT Kqd_{ZERO<RealT>};
        RealT Tlpqd_{static_cast<RealT>(5.0)};
        RealT VerMn_{static_cast<RealT>(-0.1)};
        RealT VerMx_{static_cast<RealT>(0.1)};
        RealT Vfrz_{static_cast<RealT>(0.7)};
        RealT ImaxTD_{static_cast<RealT>(1.7)};
        RealT Viqlim_{static_cast<RealT>(1.6)};

        /// Derived from the parameters and the initial operating point
        RealT var_on_{ZERO<RealT>};
        RealT pfa_on_{ZERO<RealT>};
        RealT qref_on_{ZERO<RealT>};
        RealT pprio_{ZERO<RealT>};
        RealT Iqlim_{ZERO<RealT>};
        RealT Iplim_{ZERO<RealT>};
        RealT Vtmin_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT qgen_set_{ZERO<RealT>};
        ScalarT vref_set_{ZERO<RealT>};
        ScalarT qref_set_{ZERO<RealT>};
        ScalarT pfaref_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
