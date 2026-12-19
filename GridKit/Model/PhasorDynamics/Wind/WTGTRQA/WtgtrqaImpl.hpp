/**
 * @file WtgtrqaImpl.hpp
 * @brief WTGTRQA equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGTRQA/Wtgtrqa.hpp>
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
      Wtgtrqa<scalar_type, index_type>::Wtgtrqa(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Wtgtrqa<scalar_type, index_type>::~Wtgtrqa() = default;

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::allocate()
      {
        constexpr auto OMEGAREF = static_cast<size_t>(InternalVariablesT::OMEGAREF);
        constexpr auto PREF     = static_cast<size_t>(InternalVariablesT::PREF);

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
        if (auto port = ports_.out.template get<WtgtrqaSignalOutputs::pref>())
        {
          port.link(&y[PREF], &this->getVariableIndex(static_cast<IdxT>(PREF)));
        }
        if (auto port = ports_.out.template get<WtgtrqaSignalOutputs::speedref>())
        {
          port.link(&y[OMEGAREF], &this->getVariableIndex(static_cast<IdxT>(OMEGAREF)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgtrqa<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgtrqa");
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        checks.check(std::isfinite(va_component_base_) && va_component_base_ > 0, "component power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(Tp_ > 0 && Twref_ > 0, "Tp and Twref must be positive");
        checks.check(Kpp_ >= 0 && Kip_ > 0, "Kpp must be nonnegative and Kip positive");
        checks.check(Temin_ < Temax_, "torque limits must be ordered");
        checks.check(P1_ < P2_ && P2_ < P3_ && P3_ < P4_, "power breakpoints must increase");
        checks.check(Spd1_ > 0 && Spd1_ <= Spd2_ && Spd2_ <= Spd3_ && Spd3_ <= Spd4_, "speeds must be positive and nondecreasing");

        return checks;
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::initialize()
      {
        constexpr auto OMEGAREF = static_cast<size_t>(InternalVariablesT::OMEGAREF);
        constexpr auto PMEAS    = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto XPIT     = static_cast<size_t>(InternalVariablesT::XPIT);
        constexpr auto ET       = static_cast<size_t>(InternalVariablesT::ET);
        constexpr auto TE       = static_cast<size_t>(InternalVariablesT::TE);
        constexpr auto PREF     = static_cast<size_t>(InternalVariablesT::PREF);

        if (!this->readyToInitialize("Wtgtrqa"))
          return 1;
        const ScalarT ws[] = {ScalarT{pe_}, ScalarT{speed_}, ScalarT{pext_}, ScalarT{dip_}};
        ScalarT       y[Utilities::enum_size<InternalVariablesT>()]{};
        if (dip_ != 0 || speed_ <= -1)
        {
          Log::error() << "Wtgtrqa: invalid speed or voltage dip\n";
          return 1;
        }
        const RealT torque = this->toComponentBase(pref_) / (1 + speed_);
        const RealT error  = Tflag_ ? this->toComponentBase(pext_ - pe_) / (1 + speed_) : speed_ - speedref_;
        RealT       input;
        if (!Math::iclamp(torque, Temin_, Temax_, input))
        {
          Log::error() << "Wtgtrqa: infeasible torque\n";
          return 1;
        }
        y[OMEGAREF] = speedref_;
        y[PMEAS]    = this->toComponentBase(pe_);
        y[XPIT]     = input - Kpp_ * error;
        y[ET]       = error;
        y[TE]       = torque;
        y[PREF]     = pref_;

        return this->finishInitialization(*this, y, nullptr, ws);
      }

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::tagDifferentiable()
      {
        constexpr auto OMEGAREF = static_cast<size_t>(InternalVariablesT::OMEGAREF);
        constexpr auto PMEAS    = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto XPIT     = static_cast<size_t>(InternalVariablesT::XPIT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OMEGAREF] = true;
        tag_[PMEAS]    = true;
        tag_[XPIT]     = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto PE    = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto OMEGA = static_cast<size_t>(ExternalVariablesT::OMEGA);
        constexpr auto PEXT  = static_cast<size_t>(ExternalVariablesT::PEXT);
        constexpr auto SDIP  = static_cast<size_t>(ExternalVariablesT::SDIP);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pe>())
          ws_indices_[PE] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::speed>())
          ws_indices_[OMEGA] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pext>())
          ws_indices_[PEXT] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::dip>())
          ws_indices_[SDIP] = port.signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto PE    = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto OMEGA = static_cast<size_t>(ExternalVariablesT::OMEGA);
        constexpr auto PEXT  = static_cast<size_t>(ExternalVariablesT::PEXT);
        constexpr auto SDIP  = static_cast<size_t>(ExternalVariablesT::SDIP);

        auto* ws = ws_.getData();
        ws[PE]   = pe_;
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pe>())
          ws[PE] = port.readSignal();
        ws[OMEGA] = speed_;
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::speed>())
          ws[OMEGA] = port.readSignal();
        ws[PEXT] = pext_;
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pext>())
          ws[PEXT] = port.readSignal();
        ws[SDIP] = dip_;
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::dip>())
          ws[SDIP] = port.readSignal();
        evaluateInternalResidual(y_.getData(), yp_.getData(), nullptr, ws, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int Wtgtrqa<scalar_type, index_type>::evaluateInternalResidual(const ScalarT* y, [[maybe_unused]] const ScalarT* yp, [[maybe_unused]] const ScalarT* wb, const ScalarT* ws, ScalarT* f)
      {
        constexpr auto OMEGAREF = static_cast<size_t>(InternalVariablesT::OMEGAREF);
        constexpr auto PMEAS    = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto XPIT     = static_cast<size_t>(InternalVariablesT::XPIT);
        constexpr auto ET       = static_cast<size_t>(InternalVariablesT::ET);
        constexpr auto TE       = static_cast<size_t>(InternalVariablesT::TE);
        constexpr auto PREF     = static_cast<size_t>(InternalVariablesT::PREF);
        constexpr auto PE       = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto OMEGA    = static_cast<size_t>(ExternalVariablesT::OMEGA);
        constexpr auto PEXT     = static_cast<size_t>(ExternalVariablesT::PEXT);
        constexpr auto SDIP     = static_cast<size_t>(ExternalVariablesT::SDIP);

        const ScalarT speed  = ONE<RealT> + ws[OMEGA];
        const ScalarT target = Spd1_ + Math::linseg(y[PMEAS], P1_, P2_, Spd2_ - Spd1_)
                               + Math::linseg(y[PMEAS], P2_, P3_, Spd3_ - Spd2_) + Math::linseg(y[PMEAS], P3_, P4_, Spd4_ - Spd3_);
        const ScalarT error = static_cast<RealT>(Tflag_) * (this->toComponentBase(ws[PEXT]) - y[PMEAS]) / speed + static_cast<RealT>(!Tflag_) * (ws[OMEGA] - y[OMEGAREF]);
        f[OMEGAREF]         = -yp[OMEGAREF] + (target - ONE<RealT> - y[OMEGAREF]) / Twref_;
        f[PMEAS]            = -yp[PMEAS] + (this->toComponentBase(ws[PE]) - y[PMEAS]) / Tp_;
        f[XPIT]             = -yp[XPIT] + (ONE<RealT> - ws[SDIP]) * Math::antiwindup(y[XPIT], Kip_ * y[ET], Temin_, Temax_);
        f[ET]               = -y[ET] + error;
        f[TE]               = -y[TE] + Math::clamp(Kpp_ * y[ET] + y[XPIT], Temin_, Temax_);
        f[PREF]             = -this->toComponentBase(y[PREF]) + speed * y[TE];

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Wtgtrqa");
        mva_   = parameters.requireReal(Params::mva);
        Tflag_ = parameters.readBool(Params::Tflag).value_or(Tflag_);
        Kpp_   = parameters.requireReal(Params::Kpp);
        Kip_   = parameters.requireReal(Params::Kip);
        Tp_    = parameters.readReal(Params::Tp).value_or(Tp_);
        Twref_ = parameters.readReal(Params::Twref).value_or(Twref_);
        Temin_ = parameters.readReal(Params::Temin).value_or(Temin_);
        Temax_ = parameters.readReal(Params::Temax).value_or(Temax_);
        P1_    = parameters.readReal(Params::P1).value_or(P1_);
        P2_    = parameters.readReal(Params::P2).value_or(P2_);
        P3_    = parameters.readReal(Params::P3).value_or(P3_);
        P4_    = parameters.readReal(Params::P4).value_or(P4_);
        Spd1_  = parameters.readReal(Params::Spd1).value_or(Spd1_);
        Spd2_  = parameters.readReal(Params::Spd2).value_or(Spd2_);
        Spd3_  = parameters.readReal(Params::Spd3).value_or(Spd3_);
        Spd4_  = parameters.readReal(Params::Spd4).value_or(Spd4_);
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Wtgtrqa");
          pe_                       = initial_values.requireReal(InitialValue::pe);
          speed_                    = initial_values.requireReal(InitialValue::speed);
          pext_                     = initial_values.requireReal(InitialValue::pext);
          dip_                      = initial_values.requireReal(InitialValue::dip);
          pref_                     = initial_values.requireReal(InitialValue::pref);
          speedref_                 = initial_values.requireReal(InitialValue::speedref);
          this->has_initial_values_ = true;
        }
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgtrqa<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto OMEGAREF = static_cast<size_t>(InternalVariablesT::OMEGAREF);
        constexpr auto PMEAS    = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto TE       = static_cast<size_t>(InternalVariablesT::TE);
        constexpr auto PREF     = static_cast<size_t>(InternalVariablesT::PREF);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::pref, [this]
                      { return y_.getData()[PREF]; });
        monitor_->set(Variable::speedref, [this]
                      { return y_.getData()[OMEGAREF]; });
        monitor_->set(Variable::te, [this]
                      { return y_.getData()[TE]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PMEAS]; });
      }
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
