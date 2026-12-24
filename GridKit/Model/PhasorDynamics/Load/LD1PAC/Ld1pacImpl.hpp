/**
 * @file Ld1pacImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LD1PAC load model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LD1PAC/Ld1pac.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LD1PAC/Ld1pacData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
      size_   = static_cast<IdxT>(Utilities::enum_size<Ld1pacInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<Ld1pacExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<Ld1pacCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Ld1pac<scalar_type, index_type>::~Ld1pac() = default;

    /**
     * @brief Validate the LD1PAC configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ld1pac<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ld1pac");

      bus_ports_.verify(checks, this->parent_);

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

      this->verifySignalInputs(ports_, checks);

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
      if (!this->verifyAndLog())
      {
        Log::error() << "Ld1pac: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto*       y   = y_.getData();
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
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
      y[Y_IR] = ir_;
      y[Y_II] = ii_;

      w[FREQ] = ScalarT{freq_};

      w_.setDataUpdated();
      auto* h = h_.getData();
      h[H_IR] = y[Y_IR];
      h[H_II] = y[Y_II];
      h_.setDataUpdated();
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
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[VF]   = in_service_;
      tag_[FF]   = in_service_;
      tag_[TEMP] = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::scatter()
    {
      const auto* h   = h_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      if (bus.canScatter())
      {
        bus->Ir() += h[H_IR];
        bus->Ii() += h[H_II];
      }
    }

    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ld1pac<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ld1pac<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT vf   = y[VF];
      const ScalarT ff   = y[FF];
      const ScalarT temp = y[TEMP];
      const ScalarT ir   = y[Y_IR];
      const ScalarT ii   = y[Y_II];

      const ScalarT vf_dot   = yp[VF];
      const ScalarT ff_dot   = yp[FF];
      const ScalarT temp_dot = yp[TEMP];

      const ScalarT freq = w[FREQ];

      const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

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
      f[Y_IR] = -this->toComponentBase(ir) - g * vr - b * vi;
      f[Y_II] = -this->toComponentBase(ii) - g * vi + b * vr;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ld1pac<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT* y,
        const ScalarT*,
        const ScalarT*,
        ScalarT* h)
    {
      h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
      h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. The operating point supplies the required values.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ld1pac");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Ld1pac");

      ir_   = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_   = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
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
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
      monitor_->set(Variable::temp, [this]
                    { return y_.getData()[TEMP]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Ld1pac<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<LD1PAC_MANIFEST>({&TV_, &Tf_});

      Gst_ = Rstall_ / (Rstall_ * Rstall_ + Xstall_ * Xstall_);
      Bst_ = Xstall_ / (Rstall_ * Rstall_ + Xstall_ * Xstall_);
      Vbk_ = Vbrk_;
      if (MBase_ < ZERO<RealT>)
      {
        Vbk_ = Vbrk_ * (ONE<RealT> - LFadj_ * (ONE<RealT> + MBase_));
      }
    }

  } // namespace PhasorDynamics
} // namespace GridKit
