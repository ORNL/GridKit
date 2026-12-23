/**
 * @file Wt4e1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT4E1 electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E1/Wt4e1Data.hpp>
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
      /// Internal variables of a `Wt4e1`.
      enum class Wt4e1InternalVariables : size_t
      {
        VQ,    ///< \f$V_Q\f$ Terminal voltage reference
        IQ,    ///< \f$I_q\f$ Terminal voltage control integrator (component base)
        XPV,   ///< \f$x_\mathrm{PV}\f$ Voltage regulator proportional path (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XIV,   ///< \f$x_\mathrm{IV}\f$ Voltage regulator integrator (component base)
        QORD,  ///< \f$Q_\mathrm{ord}\f$ Plant reactive-power order (component base)
        PM,    ///< \f$P_M\f$ Filtered power of the power-factor control (component base)
        PF,    ///< \f$P_F\f$ Filtered power of the active-power control (component base)
        XDP,   ///< \f$x_{\Delta P}\f$ Active-power regulator integrator (component base)
        XF,    ///< \f$x_F\f$ Rate feedback state (component base)
        QCMD,  ///< \f$Q_\mathrm{cmd}\f$ Limited reactive-power command (component base)
        DP,    ///< \f$\Delta P\f$ Active-power regulator output (component base)
        ICIRC, ///< \f$I_\mathrm{circ}\f$ Current left on the current circle (component base)
        IQMAX, ///< \f$I_q^{\max}\f$ Reactive-current limit (component base)
        IPMAX, ///< \f$I_p^{\max}\f$ Active-current limit (component base)
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command (system base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
      };

      /// External signal variables of a `Wt4e1`.
      enum class Wt4e1ExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        QELEC,  ///< \f$Q_\mathrm{e}\f$ Reactive power of the converter on system base
        VREF,   ///< \f$V_\mathrm{ref}\f$ Plant voltage reference
        QREF,   ///< \f$Q_\mathrm{ref}\f$ Reactive-power reference on system base
        PFAREF, ///< \f$\phi_\mathrm{ref}\f$ Power-factor angle reference
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      /**
       * @brief Type 4 wind-turbine electrical control model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt4e1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = Wt4e1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt4e1, Wt4e1Data>;

      public:
        explicit Wt4e1(const ModelDataT& data);
        ~Wt4e1();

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

        /// Invert the smooth high-value gate.
        RealT inverseMax(RealT value, RealT other, RealT on) const;

        /// Invert the smooth low-value gate.
        RealT inverseMin(RealT value, RealT other, RealT on) const;

        /// Smooth nonnegative square root.
        static __attribute__((always_inline)) inline ScalarT sqrtramp(ScalarT x);

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        RealT mva_{static_cast<RealT>(100.0)};
        bool  pfaflg_{false};
        bool  varflg_{true};
        bool  Pqflag_{false};
        RealT Tfv_{static_cast<RealT>(0.15)};
        RealT Kpv_{static_cast<RealT>(18.0)};
        RealT Kiv_{static_cast<RealT>(5.0)};
        RealT Kpp_{static_cast<RealT>(0.05)};
        RealT Kip_{static_cast<RealT>(0.1)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf_{static_cast<RealT>(0.08)};
        RealT Qmax_{static_cast<RealT>(0.47)};
        RealT Qmin_{static_cast<RealT>(-0.47)};
        RealT Ipmax_{static_cast<RealT>(1.1)};
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT dPmax_{static_cast<RealT>(0.5)};
        RealT dPmin_{static_cast<RealT>(-0.5)};
        RealT Tpwr_{static_cast<RealT>(0.05)};
        RealT Kqi_{static_cast<RealT>(0.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Kvi_{static_cast<RealT>(120.0)};
        RealT Tv_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT ImaxTD_{static_cast<RealT>(1.7)};
        RealT Iphl_{static_cast<RealT>(1.11)};
        RealT Iqhl_{static_cast<RealT>(1.11)};

        /// Derived from the parameters and the initial operating point
        RealT plant_on_{ZERO<RealT>};
        RealT pf_on_{ZERO<RealT>};
        RealT qset_on_{ZERO<RealT>};
        RealT pq_on_{ZERO<RealT>};
        RealT Iplim_{ZERO<RealT>};
        RealT Iqv0_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pelec_set_{ZERO<RealT>};
        ScalarT qelec_set_{ZERO<RealT>};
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
