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
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
        : ComponentT(std::type_identity<Regca>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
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
       * @brief Access the terminal-bus real voltage component.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Regca<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      /**
       * @brief Access the terminal-bus imaginary voltage component.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Regca<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      /**
       * @brief Access the terminal-bus real-current accumulation target.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Regca<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      /**
       * @brief Access the terminal-bus imaginary-current accumulation target.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Regca<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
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

        ir_ = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_ = initial_values.readReal(InitialValue::ii).value_or(ii_);

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Params::mva)]    = parameters.readReal(Params::mva).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Tg)]     = parameters.readNonNegative(Params::Tg).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::TM)]     = parameters.readNonNegative(Params::TM).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Rqmax)]  = parameters.readReal(Params::Rqmax).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Rqmin)]  = parameters.readReal(Params::Rqmin).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Rpmax)]  = parameters.readReal(Params::Rpmax).value_or(ZERO<RealT>);
        sL_                                    = parameters.readBool(Params::sL).value_or(sL_);
        p[static_cast<size_t>(Params::IL1)]    = parameters.readReal(Params::IL1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::VL0)]    = parameters.readReal(Params::VL0).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::VL1)]    = parameters.readReal(Params::VL1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::VA0)]    = parameters.readReal(Params::VA0).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::VA1)]    = parameters.readReal(Params::VA1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Vhvmax)] = parameters.readReal(Params::Vhvmax).value_or(ZERO<RealT>);

        use_lvpl_    = static_cast<RealT>(sL_);
        bypass_lvpl_ = ONE<RealT> - use_lvpl_;

        if (p[static_cast<size_t>(RegcaParameters::Tg)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(RegcaParameters::TM)] < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        setDerivedParameters(p);
      }

      /**
       * @brief Raise the time constants to their minimum
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Regca<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        const ScalarT minimum{TIME_CONSTANT_MINIMUM};
        p[static_cast<size_t>(RegcaParameters::Tg)] = std::max(p[static_cast<size_t>(RegcaParameters::Tg)], minimum);
        p[static_cast<size_t>(RegcaParameters::TM)] = std::max(p[static_cast<size_t>(RegcaParameters::TM)], minimum);

        ScalarT* d = p + Utilities::enum_size<RegcaParameters>();

        d[static_cast<size_t>(RegcaDerivedParameters::k_base)] = this->toComponentBase(ONE<RealT>, p[static_cast<size_t>(RegcaParameters::mva)]);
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
        auto index     = [](RegcaInternalVariables variable)
        {
          return static_cast<size_t>(variable);
        };

        monitor_->set(Variable::ir, [this, index]
                      { return y_.getData()[index(RegcaInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this, index]
                      { return y_.getData()[index(RegcaInternalVariables::II)]; });
        monitor_->set(Variable::p, [this, index]
                      { return y_.getData()[index(RegcaInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this, index]
                      { return y_.getData()[index(RegcaInternalVariables::QBR)]; });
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
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();
        h_.resize(2);
        h_.setToZero();

        auto signal_size = Utilities::enum_size<RegcaExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<RegcaSignalOutputs::ir>())
        {
          port.link(&y[static_cast<size_t>(RegcaInternalVariables::IR)],
                    &(this->getVariableIndex(static_cast<IdxT>(RegcaInternalVariables::IR))));
        }

        if (auto port = ports_.out.template get<RegcaSignalOutputs::ii>())
        {
          port.link(&y[static_cast<size_t>(RegcaInternalVariables::II)],
                    &(this->getVariableIndex(static_cast<IdxT>(RegcaInternalVariables::II))));
        }

        if (auto port = ports_.out.template get<RegcaSignalOutputs::pbranch>())
        {
          port.link(&y[static_cast<size_t>(RegcaInternalVariables::PBR)],
                    &(this->getVariableIndex(static_cast<IdxT>(RegcaInternalVariables::PBR))));
        }

        if (auto port = ports_.out.template get<RegcaSignalOutputs::qbranch>())
        {
          port.link(&y[static_cast<size_t>(RegcaInternalVariables::QBR)],
                    &(this->getVariableIndex(static_cast<IdxT>(RegcaInternalVariables::QBR))));
        }

        allocated_ = true;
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
        const ScalarT* p = p_.getData();

        const RealT Rpmax  = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::Rpmax)]);
        const RealT IL1    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::IL1)]);
        const RealT VL0    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VL0)]);
        const RealT VL1    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VL1)]);
        const RealT VA0    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VA0)]);
        const RealT VA1    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VA1)]);
        const RealT Vhvmax = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::Vhvmax)]);
        const RealT mva    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::mva)]);

        Model::ConfigurationChecks checks("Regca");

        bus_ports_.verify(checks);

        checks.check(mva > ZERO<RealT>, "mva must be positive");
        checks.check(Rpmax >= ZERO<RealT>, "Rpmax must be non-negative");
        checks.check(IL1 >= ZERO<RealT>, "IL1 must be non-negative");
        checks.check(ZERO<RealT> <= VL0 && VL0 < VL1, "VL0/VL1 must satisfy 0 <= VL0 < VL1");
        checks.check(ZERO<RealT> <= VA0 && VA0 < VA1 && VA1 < Vhvmax,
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
        const ScalarT* p = p_.getData();

        const RealT Rqmax  = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::Rqmax)]);
        const RealT Rqmin  = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::Rqmin)]);
        const RealT IL1    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::IL1)]);
        const RealT VL0    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VL0)]);
        const RealT VL1    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VL1)]);
        const RealT VA0    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VA0)]);
        const RealT VA1    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::VA1)]);
        const RealT Vhvmax = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::Vhvmax)]);
        const RealT mva    = static_cast<RealT>(p[static_cast<size_t>(RegcaParameters::mva)]);

        const auto VM      = static_cast<size_t>(RegcaInternalVariables::VM);
        const auto IQ      = static_cast<size_t>(RegcaInternalVariables::IQ);
        const auto IP      = static_cast<size_t>(RegcaInternalVariables::IP);
        const auto VT      = static_cast<size_t>(RegcaInternalVariables::VT);
        const auto IR      = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II      = static_cast<size_t>(RegcaInternalVariables::II);
        const auto IQEXTRA = static_cast<size_t>(RegcaInternalVariables::IQEXTRA);
        const auto IL      = static_cast<size_t>(RegcaInternalVariables::IL);
        const auto PBR     = static_cast<size_t>(RegcaInternalVariables::PBR);
        const auto QBR     = static_cast<size_t>(RegcaInternalVariables::QBR);
        auto*      y       = y_.getData();

        const ScalarT vr = Vr();
        const ScalarT vi = Vi();
        const ScalarT vt = std::sqrt(vr * vr + vi * vi);

        if (vt <= ZERO<RealT>)
        {
          Log::error() << "Regca: terminal voltage magnitude must be positive at initialization\n";
          return 1;
        }
        if (vt < VA1)
        {
          Log::error()
              << "Regca: terminal voltage magnitude must be at least VA1 at initialization\n";
          return 1;
        }
        if (vt >= Vhvmax)
        {
          Log::error()
              << "Regca: terminal voltage magnitude must be below Vhvmax at initialization\n";
          return 1;
        }

        const ScalarT ir      = static_cast<ScalarT>(ir_);
        const ScalarT ii      = static_cast<ScalarT>(ii_);
        const ScalarT pbranch = vr * ir + vi * ii;
        const ScalarT qbranch = vi * ir - vr * ii;

        // Resolve the component-base active current through the LVACM
        // network-interface gain.
        const ScalarT lvacm = Math::linseg(vt, VA0, VA1, ONE<RealT>);
        const ScalarT ip    = this->toComponentBase(pbranch / vt, mva) / lvacm;
        const ScalarT il    = Math::linseg(vt, VL0, VL1, IL1)
                           + KL_ * Math::ramp(vt - VL1);

        if (sL_ && ip > il)
        {
          Log::error() << "Regca: initial active current exceeds the LVPL ceiling\n";
          return 1;
        }
        const ScalarT ipcmd = ip;

        // Invert the HVRCM ceiling and preserve Q.
        const RealT   margin  = Vhvmax - static_cast<RealT>(vt);
        const ScalarT iqextra = static_cast<ScalarT>(margin - iramp(margin));
        const ScalarT qnet    = this->toComponentBase(qbranch / vt, mva);
        const ScalarT iqcmd   = qnet + iqextra;

        y[VM]      = vt;
        y[VT]      = vt;
        y[IP]      = ip;
        y[IQ]      = iqcmd;
        y[IQEXTRA] = iqextra;
        y[IL]      = il;
        y[IR]      = ir;
        y[II]      = ii;
        y[PBR]     = pbranch;
        y[QBR]     = qbranch;

        ipcmd_set_ = static_cast<RealT>(this->toSystemBase(ipcmd, mva));
        iqcmd_set_ = static_cast<RealT>(this->toSystemBase(iqcmd, mva));

        // The sign of the initial reactive power selects the recovery-rate limit.
        use_rqmax_ = ZERO<RealT>;
        use_rqmin_ = ZERO<RealT>;
        if (qbranch > EPSILON && Rqmax > ZERO<RealT>)
        {
          use_rqmax_ = ONE<RealT>;
        }
        else if (qbranch < -EPSILON && Rqmin < ZERO<RealT>)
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
        tag_[static_cast<size_t>(RegcaInternalVariables::VM)] = true;
        tag_[static_cast<size_t>(RegcaInternalVariables::IQ)] = true;
        tag_[static_cast<size_t>(RegcaInternalVariables::IP)] = true;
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
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Current-command signal values on the system base.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int
      Regca<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const
      {
        const ScalarT* d = p + Utilities::enum_size<RegcaParameters>();

        const ScalarT Tg     = p[static_cast<size_t>(RegcaParameters::Tg)];
        const ScalarT TM     = p[static_cast<size_t>(RegcaParameters::TM)];
        const ScalarT Rqmax  = p[static_cast<size_t>(RegcaParameters::Rqmax)];
        const ScalarT Rqmin  = p[static_cast<size_t>(RegcaParameters::Rqmin)];
        const ScalarT Rpmax  = p[static_cast<size_t>(RegcaParameters::Rpmax)];
        const ScalarT IL1    = p[static_cast<size_t>(RegcaParameters::IL1)];
        const ScalarT VL0    = p[static_cast<size_t>(RegcaParameters::VL0)];
        const ScalarT VL1    = p[static_cast<size_t>(RegcaParameters::VL1)];
        const ScalarT VA0    = p[static_cast<size_t>(RegcaParameters::VA0)];
        const ScalarT VA1    = p[static_cast<size_t>(RegcaParameters::VA1)];
        const ScalarT Vhvmax = p[static_cast<size_t>(RegcaParameters::Vhvmax)];

        const ScalarT k_base = d[static_cast<size_t>(RegcaDerivedParameters::k_base)];

        const auto VM      = static_cast<size_t>(RegcaInternalVariables::VM);
        const auto IQ      = static_cast<size_t>(RegcaInternalVariables::IQ);
        const auto IP      = static_cast<size_t>(RegcaInternalVariables::IP);
        const auto VT      = static_cast<size_t>(RegcaInternalVariables::VT);
        const auto IR      = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II      = static_cast<size_t>(RegcaInternalVariables::II);
        const auto IQEXTRA = static_cast<size_t>(RegcaInternalVariables::IQEXTRA);
        const auto IL      = static_cast<size_t>(RegcaInternalVariables::IL);
        const auto PBR     = static_cast<size_t>(RegcaInternalVariables::PBR);
        const auto QBR     = static_cast<size_t>(RegcaInternalVariables::QBR);

        const auto IPCMD = static_cast<size_t>(RegcaExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(RegcaExternalVariables::IQCMD);

        const ScalarT vm      = y[VM];
        const ScalarT iq      = y[IQ];
        const ScalarT ip      = y[IP];
        const ScalarT vt      = y[VT];
        const ScalarT ir      = y[IR];
        const ScalarT ii      = y[II];
        const ScalarT iqextra = y[IQEXTRA];
        const ScalarT il      = y[IL];
        const ScalarT pbr     = y[PBR];
        const ScalarT qbr     = y[QBR];

        const ScalarT vm_dot = yp[VM];
        const ScalarT iq_dot = yp[IQ];
        const ScalarT ip_dot = yp[IP];

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT ipcmd = k_base * ws[IPCMD];
        const ScalarT iqcmd = k_base * ws[IQCMD];

        // Form the unconstrained current derivatives, then apply the REGCA
        // recovery rate limits in p.u./s.
        const ScalarT fq = (iqcmd - iq) / Tg;
        const ScalarT fp = (ipcmd - ip) / Tg;

        // At zero initial Q both corrections vanish, leaving fq unrestricted.
        const ScalarT iq_rate = fq + use_rqmax_ * (Math::min(fq, Rqmax) - fq)
                                + use_rqmin_ * (Math::max(fq, Rqmin) - fq);
        const ScalarT fp_limited = rrpwr(ip, fp, Rpmax);

        // The LVPL ceiling moves with sensed voltage. Its rate is the exact
        // chain rule (inside() is the linseg slope mask and ramp' = sigmoid);
        // a pinned Ip tracks the moving ceiling.
        const ScalarT vm_rate = (vt - vm) / TM;
        const ScalarT il_rate = (IL1 / (VL1 - VL0) * Math::inside(vm, VL0, VL1)
                                 + KL_ * Math::sigmoid(vm - VL1))
                                * vm_rate;
        const ScalarT lvacm = Math::linseg(vt, VA0, VA1, ONE<RealT>);
        const ScalarT qnet  = iq - iqextra;

        f[VM] = -vm_dot + vm_rate;
        f[IQ] = -iq_dot + iq_rate;
        f[IP] = -ip_dot + bypass_lvpl_ * fp_limited
                + use_lvpl_ * awmax(ip, fp_limited, il, il_rate);
        f[VT]      = -vt * vt + vr * vr + vi * vi;
        f[IR]      = -k_base * vt * ir + vi * qnet + vr * ip * lvacm;
        f[II]      = -k_base * vt * ii - vr * qnet + vi * ip * lvacm;
        f[IQEXTRA] = -Math::min(iqextra, Vhvmax - vt);
        f[IL]      = -il + Math::linseg(vm, VL0, VL1, IL1)
                + KL_ * Math::ramp(vm - VL1);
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
       * @param[in] wb Terminal-bus voltage components, unused.
       * @param[out] h Current injected into the terminal bus.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regca<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          [[maybe_unused]] const ScalarT* p,
          ScalarT*                        h) const
      {
        const auto IR = static_cast<size_t>(RegcaInternalVariables::IR);
        const auto II = static_cast<size_t>(RegcaInternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::setSignalIndices()
      {
        const auto IPCMD = static_cast<size_t>(RegcaExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(RegcaExternalVariables::IQCMD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto ipcmd_port = ports_.in.template get<RegcaSignalInputs::ipcmd>())
        {
          ws_indices_[IPCMD] = ipcmd_port.signalVariableIndex();
        }
        if (auto iqcmd_port = ports_.in.template get<RegcaSignalInputs::iqcmd>())
        {
          ws_indices_[IQCMD] = iqcmd_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Evaluate model residuals and accumulate the branch current.
       *
       * Refreshes the bus and signal interface buffers, evaluates the internal
       * and bus residuals, and accumulates the converter current into the terminal
       * bus. Unattached command ports use the setpoints latched by initialize().
       *
       * @pre The terminal-bus residual has been zeroed for this evaluation.
       */
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateResidual()
      {
        const auto IPCMD = static_cast<size_t>(RegcaExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(RegcaExternalVariables::IQCMD);

        auto* ws = ws_.getData();

        ws[IPCMD] = ipcmd_set_;
        ws[IQCMD] = iqcmd_set_;

        if (auto ipcmd_port = ports_.in.template get<RegcaSignalInputs::ipcmd>())
        {
          ws[IPCMD] = ipcmd_port.readSignal();
        }

        if (auto iqcmd_port = ports_.in.template get<RegcaSignalInputs::iqcmd>())
        {
          ws[IQCMD] = iqcmd_port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        auto*       h  = h_.getData();

        evaluateInternalResidual(y, yp, wb, ws, p_.getData(), f);
        evaluateBusResidual(y, yp, wb, p_.getData(), h);
        f_.setDataUpdated();

        Ir() += h[0];
        Ii() += h[1];
        bus_ports_.template get<ModelDataT::Buses::bus>()->getResidual().setDataUpdated();

        return 0;
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
