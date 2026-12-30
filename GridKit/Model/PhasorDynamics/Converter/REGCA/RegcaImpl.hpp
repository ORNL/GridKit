/**
 * @file RegcaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGCA phasor-dynamics converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/RegcaData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a REGCA converter from model data.
       *
       * Parameters are loaded and the monitor is created. Model-data errors
       * are recorded for verify() rather than thrown.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regca<scalar_type, index_type>::Regca(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<RegcaInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<RegcaExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<RegcaCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Regca<scalar_type, index_type>::~Regca()
      {
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Regca: Tg and TM below " << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor to keep the current-control "
                       << "and voltage-sensor lags well posed\n";
      }

      /**
       * @brief Resolve parameter-derived constants and limiter selections.
       *
       * The time constants are raised to the well-posedness floor. Complementary
       * LVPL masks keep the residual branchless.
       */
      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tg_ < TIME_CONSTANT_MINIMUM || TM_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tg_          = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        TM_          = std::max(TM_, TIME_CONSTANT_MINIMUM);
        use_lvpl_    = ZERO<RealT>;
        bypass_lvpl_ = ONE<RealT>;
        if (sL_)
        {
          use_lvpl_    = ONE<RealT>;
          bypass_lvpl_ = ZERO<RealT>;
        }

        this->setComponentBase(mva_base_ * static_cast<RealT>(1.0e6));
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * This initialization-only helper is not called by the differentiated
       * residual path.
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals `value`.
       *
       * @pre `value` is finite and strictly positive.
       */
      template <typename scalar_type, typename index_type>
      auto Regca<scalar_type, index_type>::iramp(RealT value) -> RealT
      {
        assert(std::isfinite(value) && value > ZERO<RealT>);

        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Read parameters and initial values from the model data.
       *
       * Every parameter keeps its default when omitted. Invalid values throw
       * std::invalid_argument. Integer JSON values are accepted for real
       * parameters, and the LVPL switch must be boolean.
       *
       * @param[in] data REGCA parameter data.
       */
      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::ParameterReader    parameters(data, "Regca");
        const Model::InitialValueReader initial_values(data, "Regca");

        ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_base_ = parameters.readReal(Params::mva).value_or(mva_base_);
        Tg_       = parameters.readNonNegative(Params::Tg).value_or(Tg_);
        TM_       = parameters.readNonNegative(Params::TM).value_or(TM_);
        Rqmax_    = parameters.readReal(Params::Rqmax).value_or(Rqmax_);
        Rqmin_    = parameters.readReal(Params::Rqmin).value_or(Rqmin_);
        Rpmax_    = parameters.readReal(Params::Rpmax).value_or(Rpmax_);
        sL_       = parameters.readBool(Params::sL).value_or(sL_);
        IL1_      = parameters.readReal(Params::IL1).value_or(IL1_);
        VL0_      = parameters.readReal(Params::VL0).value_or(VL0_);
        VL1_      = parameters.readReal(Params::VL1).value_or(VL1_);
        VA0_      = parameters.readReal(Params::VA0).value_or(VA0_);
        VA1_      = parameters.readReal(Params::VA1).value_or(VA1_);
        Vhvmax_   = parameters.readReal(Params::Vhvmax).value_or(Vhvmax_);

        setDerivedParameters();
      }

      /**
       * @brief Access the model monitor.
       *
       * @return Monitor for this model, or nullptr when constructed without data.
       */
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regca<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Bind monitorable variables to their internal states.
       *
       * Branch currents and powers are already on the system base and therefore
       * require no conversion before publication.
       */
      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::ir,
            [this]
            {
              const auto* y = y_.getData();
              return y[Y_IR];
            });
        monitor_->set(
            Variable::ii,
            [this]
            {
              const auto* y = y_.getData();
              return y[Y_II];
            });
        monitor_->set(
            Variable::p,
            [this]
            {
              const auto* y = y_.getData();
              return y[PBR];
            });
        monitor_->set(
            Variable::q,
            [this]
            {
              const auto* y = y_.getData();
              return y[QBR];
            });
      }

      /**
       * @brief Set the component identifier assigned by the system model.
       *
       * @param[in] component_id Component identifier.
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate model storage and connect assigned output signals.
       *
       * State, residual, tolerance, and interface buffers are sized; local index
       * maps are initialized; and assigned output signals are connected to the
       * states they publish. Repeated calls reuse the allocated model vectors.
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        h_.setToZero();
        w_.setToZero();

        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<RegcaSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &y_indices[Y_IR]);
        }

        if (auto port = ports_.out.template get<RegcaSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &y_indices[Y_II]);
        }

        if (auto port = ports_.out.template get<RegcaSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &y_indices[PBR]);
        }

        if (auto port = ports_.out.template get<RegcaSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &y_indices[QBR]);
        }

        return 0;
      }

      /**
       * @brief Validate the REGCA configuration.
       *
       * Applies the parameter conditions documented in the README, requires a
       * terminal bus, and checks that attached command ports have linked sources.
       * Operating-point admissibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regca<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regca");

        bus_ports_.verify(checks, this->parent_);

        checks.check(mva_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Rpmax_ >= ZERO<RealT>, "Rpmax must be non-negative");
        checks.check(IL1_ >= ZERO<RealT>, "IL1 must be non-negative");
        checks.check(ZERO<RealT> <= VL0_ && VL0_ < VL1_, "VL0/VL1 must satisfy 0 <= VL0 < VL1");
        checks.check(ZERO<RealT> <= VA0_ && VA0_ < VA1_ && VA1_ < Vhvmax_,
                     "VA0/VA1/Vhvmax must satisfy 0 <= VA0 < VA1 < Vhvmax");

        if (ports_.in.template get<RegcaSignalInputs::ipcmd>())
        {
          if (!ports_.in.template get<RegcaSignalInputs::ipcmd>().linked())
          {
            checks.fail("ipcmd signal attached with no linked source");
          }
        }

        if (ports_.in.template get<RegcaSignalInputs::iqcmd>())
        {
          if (!ports_.in.template get<RegcaSignalInputs::iqcmd>().linked())
          {
            checks.fail("iqcmd signal attached with no linked source");
          }
        }

        return checks;
      }

      /**
       * @brief Initialize REGCA from the state.
       *
       * Resolves the internal states and current-command setpoints from the
       * initialized terminal-bus voltage and the state terminal current, then
       * publishes the resolved commands to attached ports.
       *
       * @pre allocate() has completed, verify() reports no errors, and the
       *      terminal bus has been initialized.
       * @pre \f$V_{A1} \le V_T < V_\mathrm{hv}^{\max}\f$, and with LVPL enabled
       *      \f$I_p \le I_L\f$.
       * @post All internal derivatives are zero. Unattached command ports retain
       *       the resolved setpoints as constant commands.
       * @return Zero on success; nonzero when the operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::initialize()
      {
        auto* y = y_.getData();

        const auto&   bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        const auto&   vr  = bus->Vr();
        const auto&   vi  = bus->Vi();
        const ScalarT vt  = std::sqrt(vr * vr + vi * vi);

        if (vt <= ZERO<RealT>)
        {
          Log::error() << "Regca: terminal voltage magnitude must be positive at initialization\n";
          return 1;
        }
        if (vt < VA1_)
        {
          Log::error()
              << "Regca: terminal voltage magnitude must be at least VA1 at initialization\n";
          return 1;
        }
        if (vt >= Vhvmax_)
        {
          Log::error()
              << "Regca: terminal voltage magnitude must be below Vhvmax at initialization\n";
          return 1;
        }

        const ScalarT ir = static_cast<ScalarT>(ir_);
        const ScalarT ii = static_cast<ScalarT>(ii_);
        const ScalarT p  = vr * ir + vi * ii;
        const ScalarT q  = vi * ir - vr * ii;

        // Resolve the component-base active current through the LVACM
        // network-interface gain.
        const ScalarT lvacm = Math::linseg(vt, VA0_, VA1_, ONE<RealT>);
        const ScalarT ip    = this->toComponentBase(p / vt) / lvacm;
        const ScalarT il    = Math::linseg(vt, VL0_, VL1_, IL1_)
                           + KL_ * Math::ramp(vt - VL1_);

        if (sL_ && ip > il)
        {
          Log::error() << "Regca: initial active current exceeds the LVPL ceiling\n";
          return 1;
        }
        const ScalarT ipcmd = ip;

        // Invert the HVRCM ceiling and preserve Q.
        const RealT   margin  = Vhvmax_ - static_cast<RealT>(vt);
        const ScalarT iqextra = static_cast<ScalarT>(margin - iramp(margin));
        const ScalarT qnet    = this->toComponentBase(q / vt);
        const ScalarT iqcmd   = qnet + iqextra;

        y[VM]      = vt;
        y[VT]      = vt;
        y[IP]      = ip;
        y[IQ]      = iqcmd;
        y[IQEXTRA] = iqextra;
        y[IL]      = il;
        y[Y_IR]    = ir;
        y[Y_II]    = ii;
        y[PBR]     = p;
        y[QBR]     = q;

        ipcmd_set_ = static_cast<RealT>(this->toSystemBase(ipcmd));
        iqcmd_set_ = static_cast<RealT>(this->toSystemBase(iqcmd));

        // The sign of the initial reactive power selects the recovery-rate limit.
        use_rqmax_ = ZERO<RealT>;
        use_rqmin_ = ZERO<RealT>;
        if (q > EPSILON && Rqmax_ > ZERO<RealT>)
        {
          use_rqmax_ = ONE<RealT>;
        }
        else if (q < -EPSILON && Rqmin_ < ZERO<RealT>)
        {
          use_rqmin_ = ONE<RealT>;
        }

        // Publish the resolved system-base commands for downstream controller
        // initialization. Unattached ports retain these values as constant
        // commands.
        if (auto ipcmd_port = ports_.in.template get<RegcaSignalInputs::ipcmd>())
        {
          ipcmd_port.writeValue(ipcmd_set_);
        }
        if (auto iqcmd_port = ports_.in.template get<RegcaSignalInputs::iqcmd>())
        {
          iqcmd_port.writeValue(iqcmd_set_);
        }

        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Tag VM, IQ, and IP as differential variables.
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM] = true;
        tag_[IQ] = true;
        tag_[IP] = true;
        return 0;
      }

      /**
       * @brief Set every REGCA absolute tolerance to the solver relative tolerance.
       *
       * @param[in] rel_tol Solver relative tolerance.
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Evaluate the REGCA internal residual equations.
       *
       * Evaluates the converter states and algebraic rows in
       * RegcaInternalVariables order. The body remains branchless so sparse
       * automatic differentiation sees a configuration-independent structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal variable derivatives.
       * @param[in] w Current commands and bus voltage.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int
      Regca<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vm      = y[VM];
        const ScalarT iq      = y[IQ];
        const ScalarT ip      = y[IP];
        const ScalarT vt      = y[VT];
        const ScalarT ir      = y[Y_IR];
        const ScalarT ii      = y[Y_II];
        const ScalarT iqextra = y[IQEXTRA];
        const ScalarT il      = y[IL];
        const ScalarT pbr     = y[PBR];
        const ScalarT qbr     = y[QBR];

        const ScalarT vm_dot = yp[VM];
        const ScalarT iq_dot = yp[IQ];
        const ScalarT ip_dot = yp[IP];

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT ipcmd = this->toComponentBase(w[IPCMD]);
        const ScalarT iqcmd = this->toComponentBase(w[IQCMD]);

        // Form the unconstrained current derivatives, then apply the REGCA
        // recovery rate limits in p.u./s.
        const ScalarT fq = (iqcmd - iq) / Tg_;
        const ScalarT fp = (ipcmd - ip) / Tg_;

        // At zero initial Q both corrections vanish, leaving fq unrestricted.
        const ScalarT iq_rate = fq + use_rqmax_ * (Math::min(fq, Rqmax_) - fq)
                                + use_rqmin_ * (Math::max(fq, Rqmin_) - fq);
        const ScalarT fp_limited = rrpwr(ip, fp, Rpmax_);

        // The LVPL ceiling moves with sensed voltage. Its rate is the exact
        // chain rule (inside() is the linseg slope mask and ramp' = sigmoid);
        // a pinned Ip tracks the moving ceiling.
        const ScalarT vm_rate = (vt - vm) / TM_;
        const ScalarT il_rate = (IL1_ / (VL1_ - VL0_) * Math::inside(vm, VL0_, VL1_)
                                 + KL_ * Math::sigmoid(vm - VL1_))
                                * vm_rate;
        const ScalarT lvacm = Math::linseg(vt, VA0_, VA1_, ONE<RealT>);
        const ScalarT qnet  = iq - iqextra;

        f[VM] = -vm_dot + vm_rate;
        f[IQ] = -iq_dot + iq_rate;
        f[IP] = -ip_dot + bypass_lvpl_ * fp_limited
                + use_lvpl_ * awmax(ip, fp_limited, il, il_rate);
        f[VT]      = -vt * vt + vr * vr + vi * vi;
        f[Y_IR]    = -this->toComponentBase(vt * ir) + vi * qnet + vr * ip * lvacm;
        f[Y_II]    = -this->toComponentBase(vt * ii) - vr * qnet + vi * ip * lvacm;
        f[IQEXTRA] = -Math::min(iqextra, Vhvmax_ - vt);
        f[IL]      = -il + Math::linseg(vm, VL0_, VL1_, IL1_)
                + KL_ * Math::ramp(vm - VL1_);
        f[PBR] = -pbr + vr * ir + vi * ii;
        f[QBR] = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the current injected into the terminal bus.
       *
       * The branch-current states are already on the system base.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal variable derivatives, unused.
       * @param[in] w External inputs, unused.
       * @param[out] h Current injected into the terminal bus.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regca<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* w,
          ScalarT*                        h)
      {
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];

        return 0;
      }

      /**
       * @brief Map external variables and coupling terms to system indices
       *
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::setIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);
        h_indices_.setToConst(INVALID_INDEX<IdxT>);

        auto* w_indices = w_indices_.getData();
        auto* h_indices = h_indices_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);

        if (auto ipcmd_port = ports_.in.template get<RegcaSignalInputs::ipcmd>())
        {
          w_indices[IPCMD] = ipcmd_port.signalVariableIndex();
        }
        if (auto iqcmd_port = ports_.in.template get<RegcaSignalInputs::iqcmd>())
        {
          w_indices[IQCMD] = iqcmd_port.signalVariableIndex();
        }

        w_indices_.setDataUpdated();
        h_indices_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        w[IPCMD] = ipcmd_set_;
        w[IQCMD] = iqcmd_set_;

        if (auto ipcmd_port = ports_.in.template get<RegcaSignalInputs::ipcmd>())
        {
          w[IPCMD] = ipcmd_port.readSignal();
        }

        if (auto iqcmd_port = ports_.in.template get<RegcaSignalInputs::iqcmd>())
        {
          w[IQCMD] = iqcmd_port.readSignal();
        }

        w[VR] = bus->Vr();
        w[VI] = bus->Vi();

        w_.setDataUpdated();
      }

      /**
       * @brief Evaluate the internal and external residuals.
       *
       * Unattached command ports use the setpoints latched by initialize().
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateResidual()
      {
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* w  = w_.getData();
        auto*       f  = f_.getData();
        auto*       h  = h_.getData();

        if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
        {
          return status;
        }

        if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
        {
          return status;
        }

        f_.setDataUpdated();
        h_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Regca<scalar_type, index_type>::scatter()
      {
        const auto* h = h_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
