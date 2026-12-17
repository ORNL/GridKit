#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "TapController.hpp"

namespace GridKit::PhasorDynamics::Controller
{
  template <typename scalar_type, typename index_type>
  TapController<scalar_type, index_type>::TapController(const ModelDataT& data)
    : monitor_(std::make_unique<MonitorT>(data))
  {
    using Parameters = TapControllerParameters;
    const Model::ParameterReader parameters(data, "TapController");
    const auto                   missing = std::numeric_limits<RealT>::quiet_NaN();
    Vref_                                = parameters.readReal(Parameters::Vref).value_or(missing);
    Tapmin_                              = parameters.readReal(Parameters::Tapmin).value_or(missing);
    Tapmax_                              = parameters.readReal(Parameters::Tapmax).value_or(missing);
    Dir_                                 = parameters.readReal(Parameters::Dir).value_or(missing);
    K_                                   = parameters.readReal(Parameters::K).value_or(missing);
    T_                                   = parameters.readReal(Parameters::T).value_or(missing);
    Rmax_                                = parameters.readReal(Parameters::Rmax);
    setInitialValues(data);
    size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
    monitor_->set(TapControllerMonitorableVariables::tap, [this]
                  { return y_.getData()[static_cast<size_t>(InternalVariablesT::TAP)]; });
  }

  template <typename scalar_type, typename index_type>
  TapController<scalar_type, index_type>::~TapController() = default;

  template <typename scalar_type, typename index_type>
  void TapController<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
  {
    const Model::InitialValueReader state(data, "TapController");
    const auto                      nominal = Tapmin_ < Tapmax_ ? std::clamp(ONE<RealT>, Tapmin_, Tapmax_) : ONE<RealT>;
    tap_                                    = state.readReal(TapControllerInitialValues::tap).value_or(nominal);
  }

  template <typename scalar_type, typename index_type>
  Model::ConfigurationChecks TapController<scalar_type, index_type>::verifyParameters() const
  {
    Model::ConfigurationChecks checks("TapController");
    checks.check(std::isfinite(Vref_) && Vref_ > 0, "Vref must be finite and positive");
    checks.check(std::isfinite(Tapmin_) && std::isfinite(Tapmax_) && Tapmin_ > 0 && Tapmin_ < Tapmax_,
                 "tap limits must be finite with 0 < Tapmin < Tapmax");
    checks.check(Dir_ == -1 || Dir_ == 1, "Dir must be -1 or +1");
    checks.check(std::isfinite(K_) && K_ > 0, "K must be finite and positive");
    checks.check(std::isfinite(T_) && T_ > 0, "T must be finite and positive");
    checks.check(!Rmax_ || (std::isfinite(*Rmax_) && *Rmax_ > 0), "Rmax must be finite and positive");
    checks.check(tap_ >= Tapmin_ && tap_ <= Tapmax_, "initial tap must be within the tap limits");
    return checks;
  }

  template <typename scalar_type, typename index_type>
  Model::ConfigurationChecks TapController<scalar_type, index_type>::verify() const
  {
    auto checks = verifyParameters();
    bus_ports_.verify(checks);
    checks.check(ports_.out[TapControllerSignalOutputs::tap].connected(), "missing tap output connection");
    return checks;
  }

  template <typename scalar_type, typename index_type>
  int TapController<scalar_type, index_type>::setGridKitComponentID(IdxT id)
  {
    gridkit_component_id_ = id;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int TapController<scalar_type, index_type>::allocate()
  {
    const auto TAP = static_cast<IdxT>(InternalVariablesT::TAP);
    if (!allocated_)
      this->allocateVectors(size_);
    const auto size = static_cast<size_t>(size_);
    variable_indices_.resize(size);
    residual_indices_.resize(size);
    this->setVariableIndex(TAP, TAP);
    this->setResidualIndex(TAP, TAP);
    tag_.assign(size, true);
    wb_.resize(2);
    if (auto port = ports_.out.template get<TapControllerSignalOutputs::tap>())
      port.link(&y_.getData()[TAP], &this->getVariableIndex(TAP));
    allocated_ = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int TapController<scalar_type, index_type>::initialize()
  {
    if (!allocated_ || !this->verifyAndLog())
    {
      return 1;
    }
    const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
    const ScalarT wb[] = {bus->initialVr(), bus->initialVi()};
    const ScalarT y[]  = {ScalarT{tap_}};
    return this->finishInitialization(*this, y, wb, nullptr);
  }

  template <typename scalar_type, typename index_type>
  template <class State>
  void TapController<scalar_type, index_type>::steadyState(State& state) const
  {
    using V             = typename ModelDataT::InitialValues;
    const auto [vr, vi] = state.voltage();
    state.requireConnection(V::tap);
    state.guess(V::tap, tap_);
    state.add("regulation", [this](double tap, double vr, double vi)
              { return tapDisplacement(tap, vr, vi); },
              V::tap,
              vr,
              vi);
  }

  template <typename scalar_type, typename index_type>
  int TapController<scalar_type, index_type>::tagDifferentiable()
  {
    tag_[static_cast<size_t>(InternalVariablesT::TAP)] = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int TapController<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
  {
    abs_tol_.setToConst(ScalarT{rel_tol});
    return 0;
  }

  template <typename scalar_type, typename index_type>
  const Model::VariableMonitorBase* TapController<scalar_type, index_type>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename scalar_type, typename index_type>
  [[gnu::always_inline]] inline auto TapController<scalar_type, index_type>::tapDisplacement(
      ScalarT tap, ScalarT vr, ScalarT vi) const -> ScalarT
  {
    const auto voltage = std::sqrt(vr * vr + vi * vi);
    const auto command = tap + Dir_ * K_ * (Vref_ - voltage);
    return Math::clamp(command, Tapmin_, Tapmax_) - tap;
  }

  template <typename scalar_type, typename index_type>
  [[gnu::always_inline]] inline int TapController<scalar_type, index_type>::evaluateInternalResidual(
      const ScalarT* y, const ScalarT* yp, const ScalarT* wb, const ScalarT*, ScalarT* f)
  {
    const auto TAP  = static_cast<size_t>(InternalVariablesT::TAP);
    const auto rate = tapDisplacement(y[TAP], wb[0], wb[1]) / T_;
    f[TAP]          = -yp[TAP] + (Rmax_ ? *Rmax_ * Math::slew(rate / *Rmax_, ONE<RealT>) : rate);
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int TapController<scalar_type, index_type>::evaluateResidual()
  {
    const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
    auto*       wb  = wb_.getData();
    wb[0]           = bus->Vr();
    wb[1]           = bus->Vi();
    evaluateInternalResidual(y_.getData(), yp_.getData(), wb, nullptr, f_.getData());
    f_.setDataUpdated();
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Controller
