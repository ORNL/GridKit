/**
 * @file WtgptbImpl.hpp
 * @brief WTGPTB equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGPTB/Wtgptb.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      Wtgptb<scalar_type, index_type>::Wtgptb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Wtgptb<scalar_type, index_type>::~Wtgptb() = default;

      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::allocate()
      {
        constexpr auto THETA = static_cast<size_t>(InternalVariablesT::THETA);

        if (!allocated_)
          this->allocateVectors(size_);
        const auto size = static_cast<size_t>(size_);
        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }
        const auto signal_size = Utilities::enum_size<ExternalVariablesT>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);
        auto* y = y_.getData();
        if (auto port = ports_.out.template get<WtgptbSignalOutputs::pitch>())
        {
          port.link(&y[THETA], &this->getVariableIndex(static_cast<IdxT>(THETA)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgptb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgptb");
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        checks.check(std::isfinite(va_component_base_) && va_component_base_ > 0, "component power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(Ttheta_ > 0, "Ttheta must be positive");
        checks.check(Kpw_ >= 0 && Kiw_ >= 0 && Kpc_ >= 0 && Kic_ >= 0, "PI gains must be nonnegative");
        checks.check(Thetamin_ < Thetamax_ && Thetawmin_ < Thetawmax_ && Thetacmin_ < Thetacmax_, "pitch limits must be ordered");
        checks.check(dThetamin_ < 0 && dThetamax_ > 0, "pitch rate limits must span zero");

        return checks;
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::initialize()
      {
        constexpr auto XPIW   = static_cast<size_t>(InternalVariablesT::XPIW);
        constexpr auto XPIC   = static_cast<size_t>(InternalVariablesT::XPIC);
        constexpr auto THETA  = static_cast<size_t>(InternalVariablesT::THETA);
        constexpr auto THETAW = static_cast<size_t>(InternalVariablesT::THETAW);
        constexpr auto THETAC = static_cast<size_t>(InternalVariablesT::THETAC);

        if (!this->readyToInitialize("Wtgptb"))
          return 1;
        const ScalarT ws[] = {ScalarT{tspeed_}, ScalarT{speedref_}, ScalarT{pord_}, ScalarT{pref_}};
        ScalarT       y[Utilities::enum_size<InternalVariablesT>()]{};
        const RealT   lower = std::max(Thetacmin_, pitch_ - Thetawmax_);
        const RealT   upper = std::min(Thetacmax_, pitch_ - Thetawmin_);
        if (lower > upper || pitch_ < Thetamin_ || pitch_ > Thetamax_)
        {
          Log::error() << "Wtgptb: infeasible pitch\n";
          return 1;
        }
        const RealT theta_c = std::clamp(ZERO<RealT>, lower, upper);
        const RealT theta_w = pitch_ - theta_c;
        RealT       xw, xc;
        if (!Math::iclamp(theta_w, Thetawmin_, Thetawmax_, xw) || !Math::iclamp(theta_c, Thetacmin_, Thetacmax_, xc))
          return 1;
        y[XPIW]   = xw;
        y[XPIC]   = xc;
        y[THETA]  = pitch_;
        y[THETAW] = theta_w;
        y[THETAC] = theta_c;

        return this->finishInitialization(*this, y, nullptr, ws);
      }

      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::tagDifferentiable()
      {
        constexpr auto XPIW  = static_cast<size_t>(InternalVariablesT::XPIW);
        constexpr auto XPIC  = static_cast<size_t>(InternalVariablesT::XPIC);
        constexpr auto THETA = static_cast<size_t>(InternalVariablesT::THETA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XPIW]  = true;
        tag_[XPIC]  = true;
        tag_[THETA] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto OMEGAT   = static_cast<size_t>(ExternalVariablesT::OMEGAT);
        constexpr auto OMEGAREF = static_cast<size_t>(ExternalVariablesT::OMEGAREF);
        constexpr auto PORD     = static_cast<size_t>(ExternalVariablesT::PORD);
        constexpr auto PREF     = static_cast<size_t>(ExternalVariablesT::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgptbSignalInputs::tspeed>())
          ws_indices_[OMEGAT] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<WtgptbSignalInputs::speedref>())
          ws_indices_[OMEGAREF] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<WtgptbSignalInputs::pord>())
          ws_indices_[PORD] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<WtgptbSignalInputs::pref>())
          ws_indices_[PREF] = port.signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto OMEGAT   = static_cast<size_t>(ExternalVariablesT::OMEGAT);
        constexpr auto OMEGAREF = static_cast<size_t>(ExternalVariablesT::OMEGAREF);
        constexpr auto PORD     = static_cast<size_t>(ExternalVariablesT::PORD);
        constexpr auto PREF     = static_cast<size_t>(ExternalVariablesT::PREF);

        auto* ws   = ws_.getData();
        ws[OMEGAT] = tspeed_;
        if (auto port = ports_.in.template get<WtgptbSignalInputs::tspeed>())
          ws[OMEGAT] = port.readSignal();
        ws[OMEGAREF] = speedref_;
        if (auto port = ports_.in.template get<WtgptbSignalInputs::speedref>())
          ws[OMEGAREF] = port.readSignal();
        ws[PORD] = pord_;
        if (auto port = ports_.in.template get<WtgptbSignalInputs::pord>())
          ws[PORD] = port.readSignal();
        ws[PREF] = pref_;
        if (auto port = ports_.in.template get<WtgptbSignalInputs::pref>())
          ws[PREF] = port.readSignal();
        evaluateInternalResidual<ScalarT>(y_.getData(), yp_.getData(), nullptr, ws, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline int Wtgptb<scalar_type, index_type>::evaluateInternalResidual(const ValueT* y, [[maybe_unused]] const ValueT* yp, [[maybe_unused]] const ValueT* wb, const ValueT* ws, ValueT* f)
      {
        constexpr auto XPIW     = static_cast<size_t>(InternalVariablesT::XPIW);
        constexpr auto XPIC     = static_cast<size_t>(InternalVariablesT::XPIC);
        constexpr auto THETA    = static_cast<size_t>(InternalVariablesT::THETA);
        constexpr auto EP       = static_cast<size_t>(InternalVariablesT::EP);
        constexpr auto EOMEGA   = static_cast<size_t>(InternalVariablesT::EOMEGA);
        constexpr auto THETAW   = static_cast<size_t>(InternalVariablesT::THETAW);
        constexpr auto THETAC   = static_cast<size_t>(InternalVariablesT::THETAC);
        constexpr auto OMEGAT   = static_cast<size_t>(ExternalVariablesT::OMEGAT);
        constexpr auto OMEGAREF = static_cast<size_t>(ExternalVariablesT::OMEGAREF);
        constexpr auto PORD     = static_cast<size_t>(ExternalVariablesT::PORD);
        constexpr auto PREF     = static_cast<size_t>(ExternalVariablesT::PREF);

        const ValueT fw       = Math::antiwindup(y[XPIW], Kiw_ * y[EOMEGA], Thetawmin_, Thetawmax_);
        const ValueT fc       = Math::antiwindup(y[XPIC], Kic_ * y[EP], Thetacmin_, Thetacmax_);
        const auto   positive = [](const ValueT& x)
        { return 0.5 * (x + std::abs(x)); };
        const ValueT command = y[THETAW] + y[THETAC];
        const ValueT target  = Thetamin_ + positive(command - Thetamin_) - positive(command - Thetamax_);
        const ValueT rate    = (target - y[THETA]) / Ttheta_;
        f[XPIW]              = -yp[XPIW] + Math::antiwindup(command, fw, Thetamin_, Thetamax_);
        f[XPIC]              = -yp[XPIC] + Math::antiwindup(command, fc, Thetamin_, Thetamax_);
        f[THETA]             = -yp[THETA] + Math::aslew(rate, dThetamin_, dThetamax_);
        f[EP]                = -y[EP] + this->toComponentBase(ws[PORD] - ws[PREF]);
        f[EOMEGA]            = -y[EOMEGA] + ws[OMEGAT] - ws[OMEGAREF] + Kcc_ * y[EP];
        f[THETAW]            = -y[THETAW] + Math::clamp(Kpw_ * y[EOMEGA] + y[XPIW], Thetawmin_, Thetawmax_);
        f[THETAC]            = -y[THETAC] + Math::clamp(Kpc_ * y[EP] + y[XPIC], Thetacmin_, Thetacmax_);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Wtgptb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Wtgptb");
        mva_       = parameters.requireReal(Params::mva);
        Kpw_       = parameters.requireReal(Params::Kpw);
        Kpc_       = parameters.requireReal(Params::Kpc);
        Kiw_       = parameters.requireReal(Params::Kiw);
        Kic_       = parameters.requireReal(Params::Kic);
        Kcc_       = parameters.requireReal(Params::Kcc);
        Ttheta_    = parameters.readReal(Params::Ttheta).value_or(Ttheta_);
        Thetawmin_ = parameters.readReal(Params::Thetawmin).value_or(Thetawmin_);
        Thetawmax_ = parameters.readReal(Params::Thetawmax).value_or(Thetawmax_);
        Thetacmin_ = parameters.readReal(Params::Thetacmin).value_or(Thetacmin_);
        Thetacmax_ = parameters.readReal(Params::Thetacmax).value_or(Thetacmax_);
        Thetamin_  = parameters.readReal(Params::Thetamin).value_or(Thetamin_);
        Thetamax_  = parameters.readReal(Params::Thetamax).value_or(Thetamax_);
        dThetamin_ = parameters.readReal(Params::dThetamin).value_or(dThetamin_);
        dThetamax_ = parameters.readReal(Params::dThetamax).value_or(dThetamax_);
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Wtgptb");
          tspeed_                   = initial_values.requireReal(InitialValue::tspeed);
          speedref_                 = initial_values.requireReal(InitialValue::speedref);
          pord_                     = initial_values.requireReal(InitialValue::pord);
          pref_                     = initial_values.requireReal(InitialValue::pref);
          pitch_                    = initial_values.requireReal(InitialValue::pitch);
          this->has_initial_values_ = true;
        }
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgptb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Wtgptb<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto THETA  = static_cast<size_t>(InternalVariablesT::THETA);
        constexpr auto THETAW = static_cast<size_t>(InternalVariablesT::THETAW);
        constexpr auto THETAC = static_cast<size_t>(InternalVariablesT::THETAC);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::pitch, [this]
                      { return y_.getData()[THETA]; });
        monitor_->set(Variable::pitchw, [this]
                      { return y_.getData()[THETAW]; });
        monitor_->set(Variable::pitchc, [this]
                      { return y_.getData()[THETAC]; });
      }
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
