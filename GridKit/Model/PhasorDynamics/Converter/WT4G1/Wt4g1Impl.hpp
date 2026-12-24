/**
 * @file Wt4g1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT4G1 converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT4G1/Wt4g1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT4G1/Wt4g1Data.hpp>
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
       * @brief Construct a WT4G1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt4g1<scalar_type, index_type>::Wt4g1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt4g1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt4g1<scalar_type, index_type>::~Wt4g1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Wt4g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt4g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt4g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt4g1InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Wt4g1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt4g1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Wt4g1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Wt4g1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Wt4g1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT4G1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt4g1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt4g1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VLVPL1_ < VLVPL2_, "VLVPL1 must be less than VLVPL2");
        checks.check(VHVRCR_ > VA1_, "VHVRCR must exceed the low-voltage current logic breakpoint");
        checks.check(RIP_LVPL_ > ZERO<RealT>, "RIP_LVPL must be positive");

        auto check_attached_signal = [&]<Wt4g1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt4g1SignalInputs::ipcmd>("ipcmd");
        check_attached_signal.template operator()<Wt4g1SignalInputs::iqcmd>("iqcmd");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::initialize()
      {
        const auto IQ  = static_cast<size_t>(Wt4g1InternalVariables::IQ);
        const auto IP  = static_cast<size_t>(Wt4g1InternalVariables::IP);
        const auto VM  = static_cast<size_t>(Wt4g1InternalVariables::VM);
        const auto IQX = static_cast<size_t>(Wt4g1InternalVariables::IQX);
        const auto IR  = static_cast<size_t>(Wt4g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt4g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt4g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt4g1InternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wt4g1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT pbr{pbranch_};
        const ScalarT iqcmd{this->toComponentBase(iqcmd_)};

        ScalarT iqx{ZERO<RealT>};
        if (ec > VHVRCR_)
        {
          iqx = CurHVRCR_;
        }

        y[IQ]  = iqcmd;
        y[IP]  = this->toComponentBase(pbr / ec) / Math::linseg(ec, VA0_, VA1_, ONE<RealT>);
        y[VM]  = ec;
        y[IQX] = iqx;
        y[IR]  = ir_;
        y[II]  = ii_;
        y[PBR] = pbranch_;
        y[QBR] = qbranch_;

        ports_.in.template get<Wt4g1SignalInputs::ipcmd>().writeValue(ScalarT{ipcmd_});
        ports_.in.template get<Wt4g1SignalInputs::iqcmd>().writeValue(ScalarT{iqcmd_});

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
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto IQ = static_cast<size_t>(Wt4g1InternalVariables::IQ);
        const auto IP = static_cast<size_t>(Wt4g1InternalVariables::IP);
        const auto VM = static_cast<size_t>(Wt4g1InternalVariables::VM);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ] = true;
        tag_[IP] = true;
        tag_[VM] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::setSignalIndices()
      {
        const auto IPCMD = static_cast<size_t>(Wt4g1ExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Wt4g1ExternalVariables::IQCMD);

        ws_indices_[IPCMD] = ports_.in.template get<Wt4g1SignalInputs::ipcmd>().signalVariableIndex();
        ws_indices_[IQCMD] = ports_.in.template get<Wt4g1SignalInputs::iqcmd>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::evaluateResidual()
      {
        const auto IPCMD = static_cast<size_t>(Wt4g1ExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Wt4g1ExternalVariables::IQCMD);

        auto* ws = ws_.getData();

        ws[IPCMD] = ports_.in.template get<Wt4g1SignalInputs::ipcmd>().readSignal();
        ws[IQCMD] = ports_.in.template get<Wt4g1SignalInputs::iqcmd>().readSignal();

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt4g1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt4g1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto IQ  = static_cast<size_t>(Wt4g1InternalVariables::IQ);
        const auto IP  = static_cast<size_t>(Wt4g1InternalVariables::IP);
        const auto VM  = static_cast<size_t>(Wt4g1InternalVariables::VM);
        const auto IQX = static_cast<size_t>(Wt4g1InternalVariables::IQX);
        const auto IR  = static_cast<size_t>(Wt4g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt4g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt4g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt4g1InternalVariables::QBR);

        const auto IPCMD = static_cast<size_t>(Wt4g1ExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Wt4g1ExternalVariables::IQCMD);

        const ScalarT iq  = y[IQ];
        const ScalarT ip  = y[IP];
        const ScalarT vm  = y[VM];
        const ScalarT iqx = y[IQX];
        const ScalarT ir  = y[IR];
        const ScalarT ii  = y[II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT iq_dot = yp[IQ];
        const ScalarT ip_dot = yp[IP];
        const ScalarT vm_dot = yp[VM];

        const ScalarT ipcmd = this->toComponentBase(ws[IPCMD]);
        const ScalarT iqcmd = this->toComponentBase(ws[IQCMD]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT il      = Math::linseg(vm, VLVPL1_, VLVPL2_, GLVPL_) + KL_ * Math::ramp(vm - VLVPL2_);
        const ScalarT ip_rate = rrpwr(ip, (ipcmd - ip) / Tipcmd_, RIP_LVPL_);
        const ScalarT ipnet   = ip * Math::linseg(ec, VA0_, VA1_, ONE<RealT>);
        const ScalarT iqnet   = iq - iqx;

        f[IQ]  = -iq_dot + (iqcmd - iq) / Tiqcmd_;
        f[IP]  = -ip_dot + ip_rate + lvpl_on_ * (Math::min(ip_rate, (il - ip) / TIME_CONSTANT_MINIMUM) - ip_rate);
        f[VM]  = -vm_dot + (ec - vm) / T_LVPL_;
        f[IQX] = -iqx + Math::clamp(iqx + ec - VHVRCR_, ZERO<RealT>, CurHVRCR_);
        f[IR]  = -this->toComponentBase(ec * ir) + vr * ipnet + vi * iqnet;
        f[II]  = -this->toComponentBase(ec * ii) + vi * ipnet - vr * iqnet;
        f[PBR] = -pbr + vr * ir + vi * ii;
        f[QBR] = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt4g1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Wt4g1InternalVariables::IR);
        const auto II = static_cast<size_t>(Wt4g1InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth rate limit in the direction that increases the magnitude
       *
       * @param[in] x State whose sign selects the limited direction.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] rate Positive rate limit.
       * @return Rate-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wt4g1<scalar_type, index_type>::rrpwr(ScalarT x, ScalarT f, RealT rate)
      {
        const ScalarT t     = std::tanh(HALF<RealT> * Math::MU<RealT> * x);
        const ScalarT abs_t = std::abs(t);
        const ScalarT w_pos = HALF<RealT> * t * (t + abs_t);
        const ScalarT w_neg = HALF<RealT> * t * (t - abs_t);
        return f + (ONE<RealT> - w_pos) * Math::ramp(-f - rate) - (ONE<RealT> - w_neg) * Math::ramp(f - rate);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt4g1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt4g1");
        const Model::ParameterReader    reader(data, "Wt4g1");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        pbranch_ = initial_values.readReal(InitialValue::pbranch).value_or(pbranch_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        ipcmd_   = initial_values.readReal(InitialValue::ipcmd).value_or(ipcmd_);
        iqcmd_   = initial_values.readReal(InitialValue::iqcmd).value_or(iqcmd_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tiqcmd_   = reader.readNonNegative(Params::Tiqcmd).value_or(Tiqcmd_);
        Tipcmd_   = reader.readNonNegative(Params::Tipcmd).value_or(Tipcmd_);
        VLVPL1_   = reader.readNonNegative(Params::VLVPL1).value_or(VLVPL1_);
        VLVPL2_   = reader.readReal(Params::VLVPL2).value_or(VLVPL2_);
        GLVPL_    = reader.readReal(Params::GLVPL).value_or(GLVPL_);
        VHVRCR_   = reader.readReal(Params::VHVRCR).value_or(VHVRCR_);
        CurHVRCR_ = reader.readNonNegative(Params::CurHVRCR).value_or(CurHVRCR_);
        RIP_LVPL_ = reader.readReal(Params::RIP_LVPL).value_or(RIP_LVPL_);
        T_LVPL_   = reader.readNonNegative(Params::T_LVPL).value_or(T_LVPL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt4g1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4g1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4g1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4g1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4g1InternalVariables::QBR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt4g1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt4g1: Tiqcmd, Tipcmd, and T_LVPL below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt4g1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tiqcmd_ < TIME_CONSTANT_MINIMUM || Tipcmd_ < TIME_CONSTANT_MINIMUM || T_LVPL_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tiqcmd_ = std::max(Tiqcmd_, TIME_CONSTANT_MINIMUM);
        Tipcmd_ = std::max(Tipcmd_, TIME_CONSTANT_MINIMUM);
        T_LVPL_ = std::max(T_LVPL_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (GLVPL_ > ZERO<RealT>)
        {
          lvpl_on_ = ONE<RealT>;
        }
        KL_  = static_cast<RealT>(100.0);
        VA0_ = static_cast<RealT>(0.4);
        VA1_ = static_cast<RealT>(0.8);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt4g1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt4g1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt4g1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt4g1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
