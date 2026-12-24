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
#include <numeric>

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
     * Operating-point feasibility is checked by initialize().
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
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::initialize()
    {
      const auto VF   = static_cast<size_t>(Ld1pacInternalVariables::VF);
      const auto FF   = static_cast<size_t>(Ld1pacInternalVariables::FF);
      const auto TEMP = static_cast<size_t>(Ld1pacInternalVariables::TEMP);
      const auto IR   = static_cast<size_t>(Ld1pacInternalVariables::IR);
      const auto II   = static_cast<size_t>(Ld1pacInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Ld1pac: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      if (auto port = ports_.in.template get<Ld1pacSignalInputs::freq>())
      {
        freq_set_ = static_cast<RealT>(port.readSignal());
      }

      const RealT freq = static_cast<RealT>(freq_set_);

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
      if (!ret)
      {
        Log::error() << "Ld1pac: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ld1pac: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ld1pac: initial active power must be drawn from the bus\n";
        return 1;
      }

      RealT loading = ONE<RealT>;
      RealT mbase   = MBase_ * static_cast<RealT>(1.0e6);
      if (MBase_ < ZERO<RealT>)
      {
        loading = -MBase_;
      }
      if (MBase_ <= ZERO<RealT>)
      {
        mbase = p * va_system_base_ / loading;
      }
      this->setComponentBase(mbase);
      Vbk_             = Vbrk_ * (ONE<RealT> + LFadj_ * (loading - ONE<RealT>) );
      const RealT load = this->toComponentBase(p);

      ret = ZERO<RealT> < Vbk_ && Vbk_ < ONE<RealT>;
      if (!ret)
      {
        Log::error() << "Ld1pac: adjusted breakdown voltage must be between 0 and 1\n";
        return 1;
      }

      ret = ec > Vbk_ && ec > Vc1off_;
      if (!ret)
      {
        Log::error() << "Ld1pac: initial voltage must be above the breakdown voltage and Vc1off\n";
        return 1;
      }

      const RealT   vf    = ec;
      const RealT   ff    = freq - ONE<RealT>;
      // Running curves behind the contactor and the thermal relay; the masks differ from one by rounding only
      const RealT   kf    = ONE<RealT> + CmpKpf_ * ff;
      const RealT   kq    = ONE<RealT> + CmpKqf_ * ff;
      const RealT   v2    = ec * ec;
      const RealT   up    = std::log(Math::ramp(ec - Vbk_) + std::numeric_limits<RealT>::epsilon());
      const RealT   dn    = std::log(Math::ramp(Vbk_ - ec) + std::numeric_limits<RealT>::epsilon());
      const RealT   shape = KP1_ * std::exp(NP1_ * up) + KP2_ * std::exp(NP2_ * dn);
      const RealT   kcon  = Math::linseg(ec, Vc2off_, Vc1off_, ONE<RealT>);
      RealT         pm{load};
      RealT         qm{ZERO<RealT>};
      RealT         kth{ONE<RealT>};
      RealT         sst{ZERO<RealT>};
      RealT         temp{ZERO<RealT>};
      constexpr int iterations = 50;
      for (int k = 0; k < iterations; ++k)
      {
        pm  = load / (kcon * kth);
        Po_ = (pm - sst * Gst_ * v2) / ((ONE<RealT> - sst) * kf) - shape;
        Qo_ = pm * std::sqrt(ONE<RealT> - CompPF_ * CompPF_) / CompPF_ - KQ1_ * std::pow(ONE<RealT> - Vbk_, NQ1_);
        if (Gst_ * Vbk_ * Vbk_ <= Po_)
        {
          break;
        }
        Vsb_ = stallBreak(Po_, KP2_, NP2_, Vbk_, Gst_);
        sst  = Math::below(ec, Vsb_);
        qm   = (ONE<RealT> - sst) * (Qo_ + KQ1_ * std::exp(NQ1_ * up) + KQ2_ * std::exp(NQ2_ * dn)) * kq + sst * Bst_ * v2;
        temp = Rstall_ * kcon * kcon * (pm * pm + qm * qm) / v2;
        kth  = ONE<RealT> - Math::linseg(temp, Th1t_, Th2t_, ONE<RealT>);
      }

      ret = Gst_ * Vbk_ * Vbk_ > Po_;
      if (!ret)
      {
        Log::error() << "Ld1pac: the stall curve does not meet the running curve\n";
        return 1;
      }

      ret = temp < Th1t_;
      if (!ret)
      {
        Log::error() << "Ld1pac: initial temperature must be below Th1t\n";
        return 1;
      }

      Bsh_ = -this->toComponentBase(vi * ir - vr * ii) / v2 - kcon * kth * qm / v2;

      y[VF]   = vf;
      y[FF]   = ff;
      y[TEMP] = temp;
      y[IR]   = ir;
      y[II]   = ii;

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
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Ld1pacExternalVariables::FREQ);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<Ld1pacSignalInputs::freq>())
      {
        ws_indices_[FREQ] = port.signalVariableIndex();
      }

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

      ws[FREQ] = freq_set_;

      if (auto port = ports_.in.template get<Ld1pacSignalInputs::freq>())
      {
        ws[FREQ] = port.readSignal();
      }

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
      const ScalarT sst  = Math::below(vf, Vsb_);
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
     * @brief Bisect a bracketed nondecreasing residual to machine rounding
     *
     * Used only by initialize().
     *
     * @param[in] a Lower endpoint.
     * @param[in] b Upper endpoint.
     * @param[in] residual Residual callable.
     * @return The endpoint with the smaller residual magnitude.
     */
    template <typename scalar_type, typename index_type>
    template <typename FuncT>
    typename Ld1pac<scalar_type, index_type>::RealT Ld1pac<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
    {
      while (true)
      {
        const RealT mid = std::midpoint(a, b);
        if (mid <= a || b <= mid)
        {
          break;
        }
        if (residual(mid) <= ZERO<RealT>)
        {
          a = mid;
        }
        else
        {
          b = mid;
        }
      }
      if (std::abs(residual(a)) <= std::abs(residual(b)))
      {
        return a;
      }
      return b;
    }

    /**
     * @brief Voltage where the running curve below breakdown meets the stall curve
     *
     * Used only by initialize().
     *
     * @param[in] po Running power at the breakdown voltage.
     * @param[in] kp2 Power coefficient below breakdown.
     * @param[in] np2 Power exponent below breakdown.
     * @param[in] vbrk Breakdown voltage.
     * @param[in] gstall Stall conductance.
     * @return Voltage of the intersection.
     */
    template <typename scalar_type, typename index_type>
    typename Ld1pac<scalar_type, index_type>::RealT Ld1pac<scalar_type, index_type>::stallBreak(RealT po, RealT kp2, RealT np2, RealT vbrk, RealT gstall)
    {
      return bisect(ZERO<RealT>, vbrk, [=](RealT v)
                    { return gstall * v * v - po - kp2 * std::pow(vbrk - v, np2); });
    }

    /**
     * @brief Read the parameters out of the model data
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

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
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
