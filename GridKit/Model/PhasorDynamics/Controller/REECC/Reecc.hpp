/**
 * @file Reecc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REECC electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECC/ReeccData.hpp>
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
      /// Internal variables of a `Reecc`.
      enum class ReeccInternalVariables : size_t
      {
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        PM,    ///< \f$P_M\f$ Filtered electrical power (component base)
        XPIQ,  ///< \f$x_Q\f$ Reactive-power control integrator
        XPIV,  ///< \f$x_V\f$ Voltage control integrator (component base)
        QV,    ///< \f$I_{QV}\f$ Lagged reactive current (component base)
        PORD,  ///< \f$P_\mathrm{ord}\f$ Active-power order (component base)
        XSOC,  ///< \f$x_\mathrm{SOC}\f$ Reduction of the state of charge
        IQINJ, ///< \f$I_{q\mathrm{inj}}\f$ Reactive-current injection (component base)
        QSEL,  ///< \f$Q_\mathrm{sel}\f$ Selected reactive-power reference (component base)
        EQ,    ///< \f$e_Q\f$ Reactive-power error (component base)
        VPIQ,  ///< \f$V_\mathrm{PI}\f$ Reactive-power control output
        EV,    ///< \f$e_V\f$ Voltage error
        IQTAB, ///< \f$I_q^\mathrm{VDL}\f$ Voltage-dependent reactive-current limit (component base)
        IPTAB, ///< \f$I_p^\mathrm{VDL}\f$ Voltage-dependent active-current limit (component base)
        ICIRC, ///< \f$I_\mathrm{circ}\f$ Current left on the current circle (component base)
        IQMAX, ///< \f$I_q^{\max}\f$ Reactive-current limit (component base)
        IPMAX, ///< \f$I_p^{\max}\f$ Active-current limit (component base)
        IQRAW, ///< \f$I_q^\mathrm{raw}\f$ Reactive current before the limit (component base)
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command (system base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
        SOC,   ///< \f$\mathrm{SOC}\f$ State of charge
      };

      /// External signal variables of a `Reecc`.
      enum class ReeccExternalVariables : size_t
      {
        PE,     ///< \f$P_\mathrm{e}\f$ Electrical power of the converter on system base
        QGEN,   ///< \f$Q_\mathrm{gen}\f$ Reactive power of the converter on system base
        PAUX,   ///< \f$P^\mathrm{aux}\f$ Auxiliary active-power signal on system base
        QEXT,   ///< \f$Q_\mathrm{ext}\f$ Reactive-power reference
        PFAREF, ///< \f$\phi_\mathrm{ref}\f$ Power-factor angle reference
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      /**
       * @brief Battery energy-storage electrical control model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Reecc : public Component<scalar_type, index_type>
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
        using ModelDataT   = ReeccData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Reecc, ReeccData>;

      public:
        explicit Reecc(const ModelDataT& data);
        ~Reecc();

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

        /// Smooth anti-windup derivative between moving limits.
        static __attribute__((always_inline)) inline ScalarT awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

        /// Smooth clamp between moving limits.
        static __attribute__((always_inline)) inline ScalarT clampMoving(ScalarT x, ScalarT lower, ScalarT upper);

        /// Smooth nonnegative square root.
        static __attribute__((always_inline)) inline ScalarT sqrtramp(ScalarT x);

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        bool  PfFlag_{false};
        bool  VFlag_{false};
        bool  QFlag_{false};
        bool  Pqflag_{false};
        RealT Vdip_{static_cast<RealT>(0.85)};
        RealT Vup_{static_cast<RealT>(1.15)};
        RealT Trv_{static_cast<RealT>(0.02)};
        RealT dbd1_{static_cast<RealT>(-0.05)};
        RealT dbd2_{static_cast<RealT>(0.05)};
        RealT kqv_{static_cast<RealT>(5.0)};
        RealT Iqh1_{static_cast<RealT>(0.75)};
        RealT Iql1_{static_cast<RealT>(-0.75)};
        RealT Vref0_{ZERO<RealT>};
        RealT Tp_{static_cast<RealT>(0.02)};
        RealT Qmax_{static_cast<RealT>(0.436)};
        RealT Qmin_{static_cast<RealT>(-0.436)};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Kqp_{ZERO<RealT>};
        RealT Kqi_{static_cast<RealT>(0.1)};
        RealT Kvp_{static_cast<RealT>(18.0)};
        RealT Kvi_{static_cast<RealT>(5.0)};
        RealT Tiq_{static_cast<RealT>(0.02)};
        RealT dPmax_{static_cast<RealT>(99.0)};
        RealT dPmin_{static_cast<RealT>(-99.0)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{static_cast<RealT>(-1.0)};
        RealT Tpord_{static_cast<RealT>(0.02)};
        RealT Imax_{static_cast<RealT>(1.3)};
        RealT T_{static_cast<RealT>(3600.0)};
        RealT SOCini_{static_cast<RealT>(0.5)};
        RealT SOCmax_{static_cast<RealT>(0.8)};
        RealT SOCmin_{static_cast<RealT>(0.2)};
        RealT vq1_{ZERO<RealT>};
        RealT lq1_{static_cast<RealT>(0.75)};
        RealT vq2_{static_cast<RealT>(0.2)};
        RealT lq2_{static_cast<RealT>(0.75)};
        RealT vq3_{static_cast<RealT>(0.5)};
        RealT lq3_{static_cast<RealT>(0.75)};
        RealT vq4_{ONE<RealT>};
        RealT lq4_{static_cast<RealT>(0.75)};
        RealT vp1_{static_cast<RealT>(0.2)};
        RealT lp1_{static_cast<RealT>(1.11)};
        RealT vp2_{static_cast<RealT>(0.5)};
        RealT lp2_{static_cast<RealT>(1.11)};
        RealT vp3_{static_cast<RealT>(0.75)};
        RealT lp3_{static_cast<RealT>(1.11)};
        RealT vp4_{ONE<RealT>};
        RealT lp4_{static_cast<RealT>(1.11)};
        RealT MVABase_{static_cast<RealT>(100.0)};

        /// Derived from the parameters and the initial operating point
        RealT pf_on_{ZERO<RealT>};
        RealT q_on_{ZERO<RealT>};
        RealT pi_on_{ZERO<RealT>};
        RealT direct_on_{ZERO<RealT>};
        RealT pq_on_{ZERO<RealT>};
        RealT ksoc_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};
        RealT Vref_{ZERO<RealT>};

        /// Values of unattached signal inputs
        ScalarT pe_set_{ZERO<RealT>};
        ScalarT qgen_set_{ZERO<RealT>};
        ScalarT paux_set_{ZERO<RealT>};
        ScalarT qext_set_{ZERO<RealT>};
        ScalarT pfaref_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
