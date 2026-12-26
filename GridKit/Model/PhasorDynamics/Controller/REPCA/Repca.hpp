/**
 * @file Repca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCA phasor-dynamics plant-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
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
      /// Internal variables of `Repca`.
      enum class RepcaInternalVariables : size_t
      {
        VMEAS,  ///< \f$V^\mathrm{meas}\f$ Differential filtered regulated voltage [p.u.]
        QMEAS,  ///< \f$Q^\mathrm{meas}\f$ Differential filtered reactive power on component base [p.u.]
        XQPI,   ///< \f$x_Q^\mathrm{PI}\f$ Differential reactive-power PI state on component base [p.u.]
        XQLAG,  ///< \f$x_Q^\mathrm{lag}\f$ Differential reactive-command lead-lag state on component base [p.u.]
        PMEAS,  ///< \f$P^\mathrm{meas}\f$ Differential filtered active power on component base [p.u.]
        XPPI,   ///< \f$x_P^\mathrm{PI}\f$ Differential active-power PI state on component base [p.u.]
        PREF,   ///< \f$P^\mathrm{ref}\f$ Differential active-power command lag state on component base [p.u.]
        V,      ///< \f$V\f$ Algebraic regulated-bus voltage magnitude [p.u.]
        VLDC,   ///< \f$V^\mathrm{ldc}\f$ Algebraic line-drop compensated voltage magnitude [p.u.]
        VDROOP, ///< \f$V^\mathrm{droop}\f$ Algebraic reactive-droop-compensated voltage [p.u.]
        VCTRL,  ///< \f$V^\mathrm{ctrl}\f$ Algebraic selected voltage-measurement input [p.u.]
        SFRZ,   ///< \f$s_\mathrm{frz}\f$ Algebraic reactive-power PI voltage-enable gate [-]
        ERQ,    ///< \f$e_\mathrm{RQ}\f$ Algebraic selected reactive-loop error [p.u.]
        ERQDB,  ///< \f$e_\mathrm{RQ}^\mathrm{db}\f$ Algebraic deadbanded reactive-loop error [p.u.]
        ERQLIM, ///< \f$e_\mathrm{RQ}^\mathrm{lim}\f$ Algebraic limited reactive-loop error [p.u.]
        QPI,    ///< \f$Q^\mathrm{PI}\f$ Algebraic reactive-power PI output on component base [p.u.]
        QEXT,   ///< \f$Q^\mathrm{ext}\f$ Algebraic reactive-power command on system base [p.u.]
        EF,     ///< \f$e_f\f$ Algebraic frequency error after deadband [p.u.]
        EP,     ///< \f$e_P\f$ Algebraic active-power control error on component base [p.u.]
        EPLIM,  ///< \f$e_P^\mathrm{lim}\f$ Algebraic limited active-power control error on component base [p.u.]
        PPI,    ///< \f$P^\mathrm{PI}\f$ Algebraic active-power PI output on component base [p.u.]
        PEXT,   ///< \f$P^\mathrm{ext}\f$ Algebraic active-power command on system base [p.u.]
      };

      /// External variables of `Repca`.
      enum class RepcaExternalVariables : size_t
      {
        IR,      ///< \f$I_\mathrm{r}\f$ Required branch-current real component on system base [p.u.]
        II,      ///< \f$I_\mathrm{i}\f$ Required branch-current imaginary component on system base [p.u.]
        P,       ///< \f$P\f$ Required branch active power on system base [p.u.]
        Q,       ///< \f$Q\f$ Required branch reactive power on system base [p.u.]
        FREQ,    ///< \f$f\f$ Optional absolute frequency input [p.u.]
        VREF,    ///< \f$V^\mathrm{ref}\f$ Optional voltage-control reference [p.u.]
        PREF,    ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Optional plant active-power reference on system base [p.u.]
        QREF,    ///< \f$Q^\mathrm{ref}\f$ Optional reactive-power reference on system base [p.u.]
        FREQREF, ///< \f$f^\mathrm{ref}\f$ Optional absolute frequency reference [p.u.]
      };

      /// Derived constants of `Repca`
      enum class RepcaDerivedParameters : size_t
      {
        q_feedback_gain, ///< \f$K_i/K_p\f$, or zero when \f$K_p = 0\f$
        q_integral_gain, ///< \f$K_i\f$ when \f$K_p = 0\f$, or zero
        p_feedback_gain, ///< \f$K_{ig}/K_{pg}\f$, or zero when \f$K_{pg} = 0\f$
        p_integral_gain, ///< \f$K_{ig}\f$ when \f$K_{pg} = 0\f$, or zero
      };

      /**
       * @class Repca
       * @brief WECC renewable plant controller with reactive-power and
       *        active-power control paths.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repca final : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::p_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      public:
        using ComponentT         = Component<scalar_type, index_type>;
        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using BusT               = BusBase<ScalarT, IdxT>;
        using SignalT            = SignalNode<ScalarT, IdxT>;
        using ModelDataT         = RepcaData<RealT, IdxT>;
        using SignalNodeSetT     = SignalNodeSet<ScalarT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Repca, RepcaData>;
        using InternalVariablesT = RepcaInternalVariables;
        using ExternalVariablesT = RepcaExternalVariables;
        using DerivedParametersT = RepcaDerivedParameters;

        static constexpr RealT INITIALIZATION_TOLERANCE = static_cast<RealT>(1.0e-12);

        explicit Repca(const ModelDataT& data);

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        ~Repca();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;
        int evaluateParameterJacobian() override final;
        int evaluateHessian() override final;

        __attribute__((always_inline)) inline void setDerivedParameters(ScalarT* p) const override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            const ScalarT* p,
            ScalarT*       f) const override final;

      private:
        /// Smooth asymmetric frequency-droop response.
        static __attribute__((always_inline)) inline ScalarT droop(ScalarT error, ScalarT down, ScalarT up);

        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

        bool invertClamp(ScalarT output, RealT lower, RealT upper, ScalarT& input) const;

        bool invertDeadband(ScalarT output, RealT lower, RealT upper, ScalarT& input) const;

        static RealT logOneMinusExp(RealT x);

        ScalarT& Vr();
        ScalarT& Vi();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        static constexpr RealT INITIALIZATION_LIMIT_OFFSET = static_cast<RealT>(0.1);

        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        bool VcompFlag_{true};
        bool RefFlag_{true};
        bool Freqflag_{false};

        RealT vcomp_on_{ONE<RealT>};
        RealT vcomp_off_{ZERO<RealT>};
        RealT ref_on_{ONE<RealT>};
        RealT ref_off_{ZERO<RealT>};
        RealT freq_on_{ZERO<RealT>};

        ScalarT freqref_set_{ONE<RealT>};
        ScalarT vref_set_{ONE<RealT>};
        ScalarT qref_set_{ZERO<RealT>};
        ScalarT pref_set_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
