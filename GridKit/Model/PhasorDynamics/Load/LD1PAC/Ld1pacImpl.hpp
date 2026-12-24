/**
 * @file Ld1pacImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LD1PAC load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LD1PAC/Ld1pac.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LD1PAC/Ld1pacData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a LD1PAC load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Ld1pac<scalar_type, index_type>::Ld1pac(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Ld1pacInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Ld1pac<scalar_type, index_type>::~Ld1pac()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::allocate()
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

      const auto signal_size = Utilities::enum_size<Ld1pacExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the LD1PAC configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ld1pac<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ld1pac");

      bus_ports_.verify(checks);

      checks.check(ZERO<RealT> < CompPF_ && CompPF_ <= ONE<RealT>, "CompPF must be positive and not above 1");
      checks.check(Xstall_ > ZERO<RealT>, "Xstall must be positive");
      checks.check(Tstall_ >= static_cast<RealT>(9999.0), "Tstall must be at least 9999; stalling is not modeled");
      checks.check(NP1_ > ZERO<RealT> && NP2_ > ZERO<RealT> && NQ1_ > ZERO<RealT> && NQ2_ > ZERO<RealT>, "NP1, NP2, NQ1, and NQ2 must be positive");
      checks.check(Vc2off_ < Vc1off_, "Vc2off must be less than Vc1off");
      checks.check(Vc1on_ == Vc1off_ && Vc2on_ == Vc2off_, "Vc1on and Vc2on must equal Vc1off and Vc2off; contactor hysteresis is not modeled");
      checks.check(Tth_ > ZERO<RealT>, "Tth must be positive");
      checks.check(ZERO<RealT> < Th1t_ && Th1t_ < Th2t_, "Th1t must be positive and less than Th2t");
      checks.check(ZERO<RealT> < Vbk_ && Vbk_ < ONE<RealT>, "the breakdown voltage adjusted by LFadj must be between 0 and 1");
      checks.check(fuvr_ == ZERO<RealT>, "fuvr must be 0; undervoltage relays are not modeled");

      auto check_attached_signal = [&]<Ld1pacSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<Ld1pacSignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::initialize()
    {
      const auto VF   = static_cast<size_t>(Ld1pacInternalVariables::VF);
      const auto FF   = static_cast<size_t>(Ld1pacInternalVariables::FF);
      const auto TEMP = static_cast<size_t>(Ld1pacInternalVariables::TEMP);
      const auto IR   = static_cast<size_t>(Ld1pacInternalVariables::IR);
      const auto II   = static_cast<size_t>(Ld1pacInternalVariables::II);

      if (!this->verifyAndLog())
      {
        Log::error() << "Ld1pac: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const ScalarT vr = Vr();
      const ScalarT vi = Vi();
      const ScalarT ec = std::sqrt(vr * vr + vi * vi);
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT freq{freq_};

      const ScalarT p = -(vr * ir + vi * ii);
      ScalarT       loading{ONE<RealT>};
      ScalarT       mbase{MBase_ * static_cast<RealT>(1.0e6)};
      if (MBase_ < ZERO<RealT>)
      {
        loading = -MBase_;
      }
      if (MBase_ <= ZERO<RealT>)
      {
        mbase = p * va_system_base_ / loading;
      }
      if (mbase <= ZERO<RealT>)
      {
        Log::error() << "Ld1pac: the motor base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      const ScalarT ff   = freq - ONE<RealT>;
      const ScalarT load = this->toComponentBase(p);
      Qo_                = static_cast<RealT>(load * std::sqrt(ONE<RealT> - CompPF_ * CompPF_) / CompPF_ - KQ1_ * std::pow(ONE<RealT> - Vbk_, NQ1_));
      const ScalarT dn   = Math::ramp(Vbk_ - ec);
      const ScalarT up   = Math::ramp(ec - Vbk_);
      const ScalarT qr   = (Qo_ + KQ1_ * std::exp(NQ1_ * std::log(up + std::numeric_limits<RealT>::epsilon())) + KQ2_ * std::exp(NQ2_ * std::log(dn + std::numeric_limits<RealT>::epsilon()))) * (ONE<RealT> + CmpKqf_ * ff);
      Po_                = static_cast<RealT>(load / (ONE<RealT> + CmpKpf_ * ff) - KP1_ * std::exp(NP1_ * std::log(up + std::numeric_limits<RealT>::epsilon())) - KP2_ * std::exp(NP2_ * std::log(dn + std::numeric_limits<RealT>::epsilon())));
      const ScalarT pr   = (Po_ + KP1_ * std::exp(NP1_ * std::log(up + std::numeric_limits<RealT>::epsilon())) + KP2_ * std::exp(NP2_ * std::log(dn + std::numeric_limits<RealT>::epsilon()))) * (ONE<RealT> + CmpKpf_ * ff);
      const ScalarT sst  = Math::above(pr, Gst_ * ec * ec);
      const ScalarT bm   = qr / (ec * ec) + sst * (Bst_ - qr / (ec * ec));
      const ScalarT gm   = pr / (ec * ec) + sst * (Gst_ - pr / (ec * ec));
      const ScalarT kcon = Math::linseg(ec, Vc2off_, Vc1off_, ONE<RealT>);
      const ScalarT temp = Rstall_ * kcon * kcon * ec * ec * (gm * gm + bm * bm);
      const ScalarT kon  = kcon * (ONE<RealT> - Math::linseg(temp, Th1t_, Th2t_, ONE<RealT>));
      Bsh_               = static_cast<RealT>(-this->toComponentBase(vi * ir - vr * ii) / (ec * ec) - kon * bm);

      y[VF]   = ec;
      y[FF]   = ff;
      y[TEMP] = temp;
      y[IR]   = ir_;
      y[II]   = ii_;

      ports_.in.template get<Ld1pacSignalInputs::freq>().writeValue(ScalarT{freq_});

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
    int Ld1pac<scalar_type, index_type>::tagDifferentiable()
    {
      const auto VF   = static_cast<size_t>(Ld1pacInternalVariables::VF);
      const auto FF   = static_cast<size_t>(Ld1pacInternalVariables::FF);
      const auto TEMP = static_cast<size_t>(Ld1pacInternalVariables::TEMP);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[VF]   = true;
      tag_[FF]   = true;
      tag_[TEMP] = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Ld1pacExternalVariables::FREQ);

      ws_indices_[FREQ] = ports_.in.template get<Ld1pacSignalInputs::freq>().signalVariableIndex();

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(Ld1pacExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = ports_.in.template get<Ld1pacSignalInputs::freq>().readSignal();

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
    const Model::VariableMonitorBase* Ld1pac<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Ld1pac<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto VF   = static_cast<size_t>(Ld1pacInternalVariables::VF);
      const auto FF   = static_cast<size_t>(Ld1pacInternalVariables::FF);
      const auto TEMP = static_cast<size_t>(Ld1pacInternalVariables::TEMP);
      const auto IR   = static_cast<size_t>(Ld1pacInternalVariables::IR);
      const auto II   = static_cast<size_t>(Ld1pacInternalVariables::II);

      const auto FREQ = static_cast<size_t>(Ld1pacExternalVariables::FREQ);

      const ScalarT vf   = y[VF];
      const ScalarT ff   = y[FF];
      const ScalarT temp = y[TEMP];
      const ScalarT ir   = y[IR];
      const ScalarT ii   = y[II];

      const ScalarT vf_dot   = yp[VF];
      const ScalarT ff_dot   = yp[FF];
      const ScalarT temp_dot = yp[TEMP];

      const ScalarT freq = ws[FREQ];

      const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT up   = Math::ramp(vf - Vbk_);
      const ScalarT dn   = Math::ramp(Vbk_ - vf);
      const ScalarT pr   = (Po_ + KP1_ * std::exp(NP1_ * std::log(up + std::numeric_limits<RealT>::epsilon())) + KP2_ * std::exp(NP2_ * std::log(dn + std::numeric_limits<RealT>::epsilon()))) * (ONE<RealT> + CmpKpf_ * ff);
      const ScalarT qr   = (Qo_ + KQ1_ * std::exp(NQ1_ * std::log(up + std::numeric_limits<RealT>::epsilon())) + KQ2_ * std::exp(NQ2_ * std::log(dn + std::numeric_limits<RealT>::epsilon()))) * (ONE<RealT> + CmpKqf_ * ff);
      const ScalarT sst  = Math::above(pr, Gst_ * vf * vf);
      const ScalarT gm   = pr / (vf * vf) + sst * (Gst_ - pr / (vf * vf));
      const ScalarT bm   = qr / (vf * vf) + sst * (Bst_ - qr / (vf * vf));
      const ScalarT kcon = Math::linseg(vf, Vc2off_, Vc1off_, ONE<RealT>);
      const ScalarT kon  = kcon * (ONE<RealT> - Math::linseg(temp, Th1t_, Th2t_, ONE<RealT>));
      const ScalarT g    = kon * gm;
      const ScalarT b    = kon * bm + Bsh_;

      f[VF]   = -vf_dot + (ec - vf) / TV_;
      f[FF]   = -ff_dot + (freq - ONE<RealT> - ff) / Tf_;
      f[TEMP] = -temp_dot + (Rstall_ * kcon * kcon * vf * vf * (gm * gm + bm * bm) - temp) / Tth_;
      f[IR]   = -this->toComponentBase(ir) - g * vr - b * vi;
      f[II]   = -this->toComponentBase(ii) - g * vi + b * vr;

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
    __attribute__((always_inline)) inline int Ld1pac<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Ld1pacInternalVariables::IR);
      const auto II = static_cast<size_t>(Ld1pacInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ld1pac");
      const Model::ParameterReader    reader(data, "Ld1pac");

      ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
      freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

      TV_     = reader.readNonNegative(Params::TV).value_or(TV_);
      Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
      CompPF_ = reader.readReal(Params::CompPF).value_or(CompPF_);
      Rstall_ = reader.readNonNegative(Params::Rstall).value_or(Rstall_);
      Xstall_ = reader.readReal(Params::Xstall).value_or(Xstall_);
      Tstall_ = reader.readReal(Params::Tstall).value_or(Tstall_);
      LFadj_  = reader.readReal(Params::LFadj).value_or(LFadj_);
      KP1_    = reader.readReal(Params::KP1).value_or(KP1_);
      KP2_    = reader.readNonNegative(Params::KP2).value_or(KP2_);
      NP1_    = reader.readReal(Params::NP1).value_or(NP1_);
      NP2_    = reader.readReal(Params::NP2).value_or(NP2_);
      KQ1_    = reader.readReal(Params::KQ1).value_or(KQ1_);
      KQ2_    = reader.readReal(Params::KQ2).value_or(KQ2_);
      NQ1_    = reader.readReal(Params::NQ1).value_or(NQ1_);
      NQ2_    = reader.readReal(Params::NQ2).value_or(NQ2_);
      Vbrk_   = reader.readReal(Params::Vbrk).value_or(Vbrk_);
      CmpKpf_ = reader.readReal(Params::CmpKpf).value_or(CmpKpf_);
      CmpKqf_ = reader.readReal(Params::CmpKqf).value_or(CmpKqf_);
      Vc1off_ = reader.readReal(Params::Vc1off).value_or(Vc1off_);
      Vc2off_ = reader.readNonNegative(Params::Vc2off).value_or(Vc2off_);
      Vc1on_  = reader.readReal(Params::Vc1on).value_or(Vc1on_);
      Vc2on_  = reader.readNonNegative(Params::Vc2on).value_or(Vc2on_);
      Tth_    = reader.readReal(Params::Tth).value_or(Tth_);
      Th1t_   = reader.readReal(Params::Th1t).value_or(Th1t_);
      Th2t_   = reader.readReal(Params::Th2t).value_or(Th2t_);
      fuvr_   = reader.readReal(Params::fuvr).value_or(fuvr_);
      MBase_  = reader.readReal(Params::MBase).value_or(MBase_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(Ld1pacInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Ld1pacInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Ld1pacInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Ld1pacInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Ld1pacInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Ld1pacInternalVariables::II)]; });
      monitor_->set(Variable::temp, [this]
                    { return y_.getData()[static_cast<size_t>(Ld1pacInternalVariables::TEMP)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Ld1pac: TV and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::setDerivedParameters()
    {
      if (TV_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      TV_ = std::max(TV_, TIME_CONSTANT_MINIMUM);
      Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

      Gst_ = Rstall_ / (Rstall_ * Rstall_ + Xstall_ * Xstall_);
      Bst_ = Xstall_ / (Rstall_ * Rstall_ + Xstall_ * Xstall_);
      Vbk_ = Vbrk_;
      if (MBase_ < ZERO<RealT>)
      {
        Vbk_ = Vbrk_ * (ONE<RealT> - LFadj_ * (ONE<RealT> + MBase_));
      }
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ld1pac<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ld1pac<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ld1pac<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ld1pac<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
