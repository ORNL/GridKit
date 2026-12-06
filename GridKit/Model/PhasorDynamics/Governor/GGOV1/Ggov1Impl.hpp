/**
 * @file Ggov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GGOV1 turbine-governor model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV1/Ggov1.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {

      template <typename scalar_type, typename index_type>
      Ggov1<scalar_type, index_type>::Ggov1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size();
      }

      template <typename scalar_type, typename index_type>
      Ggov1<scalar_type, index_type>::~Ggov1() = default;

      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        this->gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      index_type Ggov1<scalar_type, index_type>::size()
      {
        constexpr auto qfuel = static_cast<IdxT>(Ggov1InternalVariables::QFUEL);
        return this->size_   = ports_.out[Ggov1SignalOutputs::qfuel] ? qfuel + 1 : qfuel;
      }

      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::allocate()
      {
        constexpr auto PMECH = static_cast<size_t>(Ggov1InternalVariables::PMECH);
        constexpr auto QFUEL = static_cast<IdxT>(Ggov1InternalVariables::QFUEL);

        this->size();
        pressure_enabled_   = ports_.in[Ggov1SignalInputs::pgas].connected();
        pressure_reference_ = pressure_enabled_ ? Preg_ : ONE<RealT>;
        this->setComponentBase(Trate_ == 0 ? this->va_system_base_ : Trate_ * 1.0e6);
        if (!this->allocated_)
        {
          this->allocateVectors(this->size_);
        }
        const auto size = static_cast<size_t>(this->size_);
        this->tag_.assign(size, false);
        this->variable_indices_.resize(size);
        this->residual_indices_.resize(size);
        for (IdxT i = 0; i < this->size_; ++i)
        {
          this->setVariableIndex(i, i);
          this->setResidualIndex(i, i);
        }
        const auto signals = Utilities::enum_size<Ggov1SignalInputs>();
        this->ws_.resize(static_cast<IdxT>(signals));
        this->ws_.setToZero();
        this->ws_indices_.assign(signals, INVALID_INDEX<IdxT>);
        if (auto port = ports_.out[Ggov1SignalOutputs::pmech])
        {
          port.link(&this->y_.getData()[PMECH], &this->getVariableIndex(static_cast<IdxT>(PMECH)));
        }
        if (auto port = ports_.out[Ggov1SignalOutputs::qfuel])
        {
          port.link(&this->y_.getData()[QFUEL], &this->getVariableIndex(QFUEL));
        }
        this->allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ggov1<scalar_type, index_type>::verify() const
      {
        constexpr auto PMECH = static_cast<size_t>(Ggov1InternalVariables::PMECH);

        Model::ConfigurationChecks checks("Ggov1");
        const RealT                base = Trate_ == 0 ? this->va_system_base_ : Trate_ * 1.0e6;
        checks.check(base > 0 && std::isfinite(base) && this->va_system_base_ > 0 && std::isfinite(this->va_system_base_)
                         && std::isfinite(base / this->va_system_base_) && std::isfinite(this->va_system_base_ / base),
                     "system and governor power bases must give finite positive conversion ratios");
        checks.check(Vmin_ <= Vmax_ && Minerr_ <= Maxerr_, "governor limits must be ordered");
        checks.check(Rclose_ < 0 && Ropen_ > 0, "actuator rates must bracket zero");
        checks.check(Tact_ > 0 && Kturb_ > 0 && T_track_ > 0, "Tact, Kturb and T_track must be positive");
        checks.check(Tb_ > 0 || Tc_ == 0, "Tc requires a positive Tb");
        checks.check(Tsb_ > 0 || Tsa_ == 0, "Tsa requires a positive Tsb");
        checks.check(Tdgov_ > 0 || Kdgov_ == 0, "Kdgov requires a positive Tdgov");
        checks.check(Ta_ > 0 || Ka_ == 0, "Ka requires a positive Ta");
        checks.check(ports_.out[Ggov1SignalOutputs::pmech].connected(), "pmech output must be assigned");
        checks.check(!ports_.in[Ggov1SignalInputs::pgas] || Preg_ > 0, "pgas requires positive Preg");
        checks.check(!ports_.out[Ggov1SignalOutputs::qfuel] || Qbase_ > 0, "qfuel requires positive Qbase");
        checks.check(R_ == 0 || (Rselect_ != 1 && Kimw_ == 0) || ports_.in[Ggov1SignalInputs::pelec].connected(),
                     "electrical feedback requires the pelec input");
        for (auto input : Utilities::enum_values<Ggov1SignalInputs>())
        {
          const auto& port = ports_.in[input];
          checks.check(!port.connected() || port.linked(), std::format("{} input must have a linked source", Utilities::enum_name(input)));
          if (input != Ggov1SignalInputs::pref && port.linked() && ports_.in[Ggov1SignalInputs::pref].linked())
          {
            checks.check(&port.readSignal() != &ports_.in[Ggov1SignalInputs::pref].readSignal(), "initialized pref must use a distinct signal");
          }
          if (this->variable_indices_.size() == static_cast<size_t>(this->size_) && port.linked())
          {
            checks.check(port.signalVariableIndex() != this->variable_indices_[PMECH], "pmech cannot drive a governor input");
            constexpr auto qfuel = static_cast<size_t>(Ggov1InternalVariables::QFUEL);
            checks.check(this->variable_indices_.size() <= qfuel || port.signalVariableIndex() != this->variable_indices_[qfuel],
                         "qfuel cannot drive a governor input");
          }
        }
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::tagDifferentiable()
      {
        constexpr auto PELEC_MEAS = static_cast<size_t>(Ggov1InternalVariables::PELEC_MEAS);
        constexpr auto XD         = static_cast<size_t>(Ggov1InternalVariables::XD);
        constexpr auto XI         = static_cast<size_t>(Ggov1InternalVariables::XI);
        constexpr auto XACT       = static_cast<size_t>(Ggov1InternalVariables::XACT);
        constexpr auto XTURB      = static_cast<size_t>(Ggov1InternalVariables::XTURB);
        constexpr auto XLOAD      = static_cast<size_t>(Ggov1InternalVariables::XLOAD);
        constexpr auto XLDINT     = static_cast<size_t>(Ggov1InternalVariables::XLDINT);
        constexpr auto XMW        = static_cast<size_t>(Ggov1InternalVariables::XMW);
        constexpr auto XACC       = static_cast<size_t>(Ggov1InternalVariables::XACC);
        constexpr auto XTEMP      = static_cast<size_t>(Ggov1InternalVariables::XTEMP);
        constexpr auto XTRACK     = static_cast<size_t>(Ggov1InternalVariables::XTRACK);

        auto& tag = this->tag_;
        std::fill(tag.begin(), tag.end(), false);
        tag[PELEC_MEAS] = Tpelec_ > 0;
        tag[XD]         = Tdgov_ > 0;
        tag[XI]         = true;
        tag[XACT]       = true;
        tag[XTURB]      = Tb_ > 0;
        tag[XLOAD]      = Tfload_ > 0;
        tag[XLDINT]     = true;
        tag[XMW]        = true;
        tag[XACC]       = Ta_ > 0;
        tag[XTEMP]      = Tsb_ > 0;
        tag[XTRACK]     = Ka_ > 0;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        this->abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        if (ports_.out[Ggov1SignalOutputs::qfuel])
        {
          this->abs_tol_.getData()[static_cast<size_t>(Ggov1InternalVariables::QFUEL)] = Qbase_ * rel_tol;
          this->abs_tol_.setDataUpdated();
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::setSignalIndices()
      {
        for (auto input : Utilities::enum_values<Ggov1SignalInputs>())
        {
          const auto& port                              = ports_.in[input];
          this->ws_indices_[static_cast<size_t>(input)] = port ? port.signalVariableIndex() : INVALID_INDEX<IdxT>;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Ggov1<scalar_type, index_type>::readSignals(ScalarT* ws) const
      {
        constexpr auto PREF   = static_cast<size_t>(Ggov1ExternalVariables::PREF);
        constexpr auto PAUX   = static_cast<size_t>(Ggov1ExternalVariables::PAUX);
        constexpr auto PMWSET = static_cast<size_t>(Ggov1ExternalVariables::PMWSET);
        constexpr auto PELEC  = static_cast<size_t>(Ggov1ExternalVariables::PELEC);
        constexpr auto LDREF  = static_cast<size_t>(Ggov1ExternalVariables::LDREF);
        constexpr auto OMEGA  = static_cast<size_t>(Ggov1ExternalVariables::OMEGA);
        constexpr auto PGAS   = static_cast<size_t>(Ggov1ExternalVariables::PGAS);

        ws[PREF]   = pref_set_;
        ws[PAUX]   = 0;
        ws[PMWSET] = pmwset_;
        ws[PELEC]  = 0;
        ws[LDREF]  = this->toSystemBase(Ldref_);
        ws[OMEGA]  = 0;
        ws[PGAS]   = 0;
        for (auto input : Utilities::enum_values<Ggov1SignalInputs>())
        {
          if (const auto& port = ports_.in[input])
          {
            ws[static_cast<size_t>(input)] = port.readSignal();
          }
        }
      }

      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::evaluateResidual()
      {
        auto* ws = this->ws_.getData();
        readSignals(ws);
        evaluateInternalResidual(this->y_.getData(), this->yp_.getData(), nullptr, ws, this->f_.getData());
        this->f_.setDataUpdated();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ggov1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline auto Ggov1<scalar_type, index_type>::fuelRequests(const ScalarT* y, const ScalarT* ws) const -> FuelRequests
      {
        constexpr auto PELEC_MEAS = static_cast<size_t>(Ggov1InternalVariables::PELEC_MEAS);
        constexpr auto XD         = static_cast<size_t>(Ggov1InternalVariables::XD);
        constexpr auto XI         = static_cast<size_t>(Ggov1InternalVariables::XI);
        constexpr auto XACT       = static_cast<size_t>(Ggov1InternalVariables::XACT);
        constexpr auto XLOAD      = static_cast<size_t>(Ggov1InternalVariables::XLOAD);
        constexpr auto XLDINT     = static_cast<size_t>(Ggov1InternalVariables::XLDINT);
        constexpr auto XMW        = static_cast<size_t>(Ggov1InternalVariables::XMW);
        constexpr auto XACC       = static_cast<size_t>(Ggov1InternalVariables::XACC);
        constexpr auto XTRACK     = static_cast<size_t>(Ggov1InternalVariables::XTRACK);
        constexpr auto FSR        = static_cast<size_t>(Ggov1InternalVariables::FSR);
        constexpr auto PREF       = static_cast<size_t>(Ggov1ExternalVariables::PREF);
        constexpr auto PAUX       = static_cast<size_t>(Ggov1ExternalVariables::PAUX);
        constexpr auto LDREF      = static_cast<size_t>(Ggov1ExternalVariables::LDREF);
        constexpr auto OMEGA      = static_cast<size_t>(Ggov1ExternalVariables::OMEGA);

        const ScalarT omega      = ws[OMEGA];
        const ScalarT feedback   = electrical_feedback_ * y[PELEC_MEAS] + valve_feedback_ * y[XACT] + governor_feedback_ * y[FSR];
        const ScalarT error      = Math::clamp(this->toComponentBase(ws[PREF] + ws[PAUX]) + y[XMW] - omega - R_ * feedback, Minerr_, Maxerr_);
        const ScalarT load_error = this->toComponentBase(ws[LDREF] + ws[PAUX]) / Kturb_ + Wfnl_ - y[XLOAD];
        const ScalarT fsrn       = Kpgov_ * error + y[XI] + derivative_gain_ * (error - y[XD]);
        const ScalarT fsrt       = Math::min(y[XLDINT] + Kpload_ * load_error, ONE<RealT>);
        const ScalarT fsra       = y[XTRACK] + T_track_ * (Ka_ * Aset_ - acceleration_gain_ * (omega - y[XACC]));
        return {fsra, fsrt, fsrn, error, load_error};
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline auto Ggov1<scalar_type, index_type>::selectFuel(ScalarT normal, ScalarT load, ScalarT acceleration) const -> ScalarT
      {
        const ScalarT load_order = normal - load_enabled_ * Math::ramp(normal - load);
        const ScalarT demand     = load_order - acceleration_enabled_ * Math::ramp(load_order - acceleration);
        return Math::clamp(demand, Vmin_, Vmax_);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline auto Ggov1<scalar_type, index_type>::pressureFactor(const ScalarT& pgas) const -> ScalarT
      {
        return ONE<RealT> - pressure_enabled_ * Math::ramp(ONE<RealT> - pgas / pressure_reference_);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int Ggov1<scalar_type, index_type>::evaluateInternalResidual(const ScalarT* y, const ScalarT* yp, const ScalarT*, const ScalarT* ws, ScalarT* f)
      {
        constexpr auto PELEC_MEAS = static_cast<size_t>(Ggov1InternalVariables::PELEC_MEAS);
        constexpr auto XD         = static_cast<size_t>(Ggov1InternalVariables::XD);
        constexpr auto XI         = static_cast<size_t>(Ggov1InternalVariables::XI);
        constexpr auto XACT       = static_cast<size_t>(Ggov1InternalVariables::XACT);
        constexpr auto XTURB      = static_cast<size_t>(Ggov1InternalVariables::XTURB);
        constexpr auto XLOAD      = static_cast<size_t>(Ggov1InternalVariables::XLOAD);
        constexpr auto XLDINT     = static_cast<size_t>(Ggov1InternalVariables::XLDINT);
        constexpr auto XMW        = static_cast<size_t>(Ggov1InternalVariables::XMW);
        constexpr auto XACC       = static_cast<size_t>(Ggov1InternalVariables::XACC);
        constexpr auto XTEMP      = static_cast<size_t>(Ggov1InternalVariables::XTEMP);
        constexpr auto XTRACK     = static_cast<size_t>(Ggov1InternalVariables::XTRACK);
        constexpr auto FSRN       = static_cast<size_t>(Ggov1InternalVariables::FSRN);
        constexpr auto FSR        = static_cast<size_t>(Ggov1InternalVariables::FSR);
        constexpr auto PMECH      = static_cast<size_t>(Ggov1InternalVariables::PMECH);
        constexpr auto QFUEL      = static_cast<IdxT>(Ggov1InternalVariables::QFUEL);
        constexpr auto PMWSET     = static_cast<size_t>(Ggov1ExternalVariables::PMWSET);
        constexpr auto PELEC      = static_cast<size_t>(Ggov1ExternalVariables::PELEC);
        constexpr auto OMEGA      = static_cast<size_t>(Ggov1ExternalVariables::OMEGA);
        constexpr auto PGAS       = static_cast<size_t>(Ggov1ExternalVariables::PGAS);

        const ScalarT omega         = ws[OMEGA];
        const auto    fuel          = fuelRequests(y, ws);
        const ScalarT flow          = pressureFactor(ws[PGAS]) * y[XACT] * (ONE<RealT> + Flag_ * omega);
        const ScalarT turbine_input = Kturb_ * (flow - Wfnl_);
        const ScalarT turbine       = y[XTURB] + turbine_lead_ * (turbine_input - y[XTURB]);
        const ScalarT exhaust       = flow * std::exp(std::min(Dm_, ZERO<RealT>) * std::log1p((Dm_ < 0) * omega));
        const ScalarT temperature   = y[XTEMP] + temperature_lead_ * (exhaust - y[XTEMP]);
        const ScalarT governor_rate = governor_tracking_ * (y[FSR] - y[XI]) + governor_integral_ * fuel.governor_error;
        const ScalarT load_rate     = load_tracking_ * (y[FSR] - y[XLDINT]) + load_integral_ * fuel.load_error;
        f[PELEC_MEAS]               = -Tpelec_ * yp[PELEC_MEAS] - y[PELEC_MEAS] + this->toComponentBase(ws[PELEC]);
        f[XD]                       = -Tdgov_ * yp[XD] - y[XD] + fuel.governor_error;
        f[XI]                       = -yp[XI] + governor_rate;
        f[XACT]                     = -yp[XACT] + Math::clamp((y[FSR] - y[XACT]) / Tact_, Rclose_, Ropen_);
        f[XTURB]                    = -Tb_ * yp[XTURB] - y[XTURB] + turbine_input;
        f[XLOAD]                    = -Tfload_ * yp[XLOAD] - y[XLOAD] + temperature;
        f[XLDINT]                   = -yp[XLDINT] + load_rate;
        f[XMW]                      = -yp[XMW] + Math::antiwindup(y[XMW], (R_ > 0) * Kimw_ * (this->toComponentBase(ws[PMWSET]) - y[PELEC_MEAS]), -1.1 * R_, 1.1 * R_);
        f[XACC]                     = -Ta_ * yp[XACC] - y[XACC] + omega;
        f[XTEMP]                    = -Tsb_ * yp[XTEMP] - y[XTEMP] + exhaust;
        f[XTRACK]                   = -tracking_time_ * yp[XTRACK] - y[XTRACK] + y[FSR];
        f[FSRN]                     = -y[FSRN] + fuel.normal;
        f[FSR]                      = -y[FSR] + selectFuel(y[FSRN], fuel.load, fuel.acceleration);
        f[PMECH]                    = -this->toComponentBase(y[PMECH]) + turbine - std::max(Dm_, ZERO<RealT>) * omega;
        if (this->size_ > QFUEL)
        {
          f[QFUEL] = -y[QFUEL] + Qbase_ * flow;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::initialize()
      {
        constexpr auto PELEC_MEAS = static_cast<size_t>(Ggov1InternalVariables::PELEC_MEAS);
        constexpr auto XD         = static_cast<size_t>(Ggov1InternalVariables::XD);
        constexpr auto XI         = static_cast<size_t>(Ggov1InternalVariables::XI);
        constexpr auto XACT       = static_cast<size_t>(Ggov1InternalVariables::XACT);
        constexpr auto XTURB      = static_cast<size_t>(Ggov1InternalVariables::XTURB);
        constexpr auto XLOAD      = static_cast<size_t>(Ggov1InternalVariables::XLOAD);
        constexpr auto XLDINT     = static_cast<size_t>(Ggov1InternalVariables::XLDINT);
        constexpr auto XTEMP      = static_cast<size_t>(Ggov1InternalVariables::XTEMP);
        constexpr auto XTRACK     = static_cast<size_t>(Ggov1InternalVariables::XTRACK);
        constexpr auto FSRN       = static_cast<size_t>(Ggov1InternalVariables::FSRN);
        constexpr auto FSR        = static_cast<size_t>(Ggov1InternalVariables::FSR);
        constexpr auto PMECH      = static_cast<size_t>(Ggov1InternalVariables::PMECH);
        constexpr auto QFUEL      = static_cast<IdxT>(Ggov1InternalVariables::QFUEL);
        constexpr auto PREF       = static_cast<size_t>(Ggov1ExternalVariables::PREF);
        constexpr auto PAUX       = static_cast<size_t>(Ggov1ExternalVariables::PAUX);
        constexpr auto PMWSET     = static_cast<size_t>(Ggov1ExternalVariables::PMWSET);
        constexpr auto PELEC      = static_cast<size_t>(Ggov1ExternalVariables::PELEC);
        constexpr auto OMEGA      = static_cast<size_t>(Ggov1ExternalVariables::OMEGA);
        constexpr auto PGAS       = static_cast<size_t>(Ggov1ExternalVariables::PGAS);

        if (!this->allocated_ || !this->verifyAndLog())
        {
          return 1;
        }

        constexpr auto                                                 size = Utilities::enum_size<Ggov1InternalVariables>();
        std::array<ScalarT, size>                                      y{}, yp{}, residual{};
        std::array<ScalarT, Utilities::enum_size<Ggov1SignalInputs>()> ws{};
        readSignals(ws.data());
        const RealT pmech   = static_cast<RealT>(this->y_.getData()[PMECH]);
        const RealT turbine = this->toComponentBase(pmech);
        const RealT flow    = Wfnl_ + turbine / Kturb_;
        const RealT pgas    = static_cast<RealT>(ws[PGAS]);
        const RealT h       = static_cast<RealT>(pressureFactor(ws[PGAS]));
        if (pressure_enabled_ && (!(pgas > 0) || !std::isfinite(pgas) || !(h > 0)))
        {
          Log::error() << "Ggov1: initial gas pressure must give a positive fuel-flow factor\n";
          return 1;
        }
        const RealT valve = flow / h;
        if (ws[OMEGA] != 0 || !std::isfinite(valve) || valve < Vmin_ || valve > Vmax_)
        {
          Log::error() << "Ggov1: power-flow initialization requires nominal speed and a feasible valve stroke\n";
          return 1;
        }
        // Invert the same monotone smooth blocks used in the residual. Try the
        // unsaturated operating point first to preserve it when no limit acts.
        const auto invert = [](auto&& function, RealT target, RealT guess, RealT lower, RealT upper)
        {
          RealT x = std::clamp(guess, lower, upper);
          for (int i = 0; i < 100; ++i)
          {
            const RealT value = function(x);
            if (std::abs(value - target) <= 8 * std::numeric_limits<RealT>::epsilon() * (1 + std::abs(target)))
            {
              break;
            }
            if (value < target)
            {
              lower = x;
            }
            else
            {
              upper = x;
            }
            x = std::midpoint(lower, upper);
          }
          return x;
        };
        const auto rate = [&](RealT input)
        { return Math::clamp(input, Rclose_, Ropen_); };
        const RealT selected = valve + Tact_ * invert(rate, 0, 0, Rclose_ - 1, Ropen_ + 1);

        y[PMECH]      = pmech;
        y[PELEC_MEAS] = this->toComponentBase(ws[PELEC]);
        y[XACT]       = valve;
        y[XTURB]      = turbine;
        y[XTEMP]      = flow;
        y[XLOAD]      = flow;
        y[XTRACK]     = selected;
        y[XLDINT]     = Kpload_ == 0 ? ONE<RealT> : selected;

        y[FSR] = selected;
        if (this->size_ > QFUEL)
        {
          y[QFUEL] = Qbase_ * flow;
        }

        // Only the normal request is unknown once the limiter states are seated.
        const auto fuel   = fuelRequests(y.data(), ws.data());
        const auto select = [&](RealT normal)
        {
          return static_cast<RealT>(selectFuel(static_cast<ScalarT>(normal), fuel.load, fuel.acceleration));
        };
        const RealT normal      = invert(select, selected, selected, Vmin_ - 1, Vmax_ + 1);
        y[FSRN]                 = normal;
        const bool  tracks      = Kpgov_ > 0 && Kigov_ > 0;
        const RealT error       = tracks ? (normal - selected) / Kpgov_ : ZERO<RealT>;
        const auto  clamp_error = [&](RealT input)
        { return Math::clamp(input, Minerr_, Maxerr_); };
        const RealT raw_error = invert(clamp_error, error, error, Minerr_ - 1, Maxerr_ + 1);
        y[XD]                 = clamp_error(raw_error);
        y[XI]                 = tracks ? selected : normal - Kpgov_ * static_cast<RealT>(y[XD]);

        const RealT feedback = electrical_feedback_ * static_cast<RealT>(y[PELEC_MEAS]) + valve_feedback_ * valve + governor_feedback_ * selected;
        const RealT pref     = this->toSystemBase(raw_error + R_ * feedback) - static_cast<RealT>(ws[PAUX]);
        ws[PREF]             = pref;
        if (!ports_.in[Ggov1SignalInputs::pmwset])
        {
          ws[PMWSET] = ws[PELEC];
        }
        evaluateInternalResidual(y.data(), yp.data(), nullptr, ws.data(), residual.data());
        for (size_t i = 0; i < static_cast<size_t>(this->size_); ++i)
        {
          const RealT value = static_cast<RealT>(residual[i]);
          if (!std::isfinite(value) || std::abs(value) > 1e-10)
          {
            Log::error() << "Ggov1: no steady operating point for " << Utilities::enum_name(static_cast<Ggov1InternalVariables>(i)) << " (residual " << value << ")\n";
            return 1;
          }
        }

        std::copy_n(y.begin(), this->size_, this->y_.getData());
        this->y_.setDataUpdated();
        this->yp_.setToZero();
        pref_set_ = pref;
        pmwset_   = static_cast<RealT>(ws[PMWSET]);
        if (auto port = ports_.in[Ggov1SignalInputs::pref])
        {
          port.writeValue(static_cast<ScalarT>(pref_set_));
        }
        std::copy(ws.begin(), ws.end(), this->ws_.getData());
        this->ws_.setDataUpdated();
        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Ggov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using P = Ggov1Parameters;
        const Model::ParameterReader reader(data, "Ggov1");
        if (auto selector = reader.readInteger(P::Rselect))
        {
          // JSON integer parameters use the model index type, including unsigned indices.
          const auto value = static_cast<std::make_signed_t<IdxT>>(*selector);
          if (value < -2 || value > 1)
          {
            throw std::invalid_argument("Ggov1: Rselect must be -2, -1, 0 or 1");
          }
          Rselect_ = static_cast<int>(value);
        }
        if (auto flag = data.parameters.find(P::Flag); flag != data.parameters.end())
        {
          if (const auto* value = std::get_if<bool>(&flag->second))
          {
            Flag_ = *value;
          }
          else
          {
            const RealT value_numeric = *reader.readReal(P::Flag);
            if (value_numeric != 0 && value_numeric != 1)
            {
              throw std::invalid_argument("Ggov1: Flag must be zero or one");
            }
            Flag_ = value_numeric == 1;
          }
        }
        Trate_   = reader.readNonNegative(P::Trate).value_or(Trate_);
        R_       = reader.readNonNegative(P::R).value_or(R_);
        Tpelec_  = reader.readNonNegative(P::Tpelec).value_or(Tpelec_);
        Maxerr_  = reader.readReal(P::Maxerr).value_or(Maxerr_);
        Minerr_  = reader.readReal(P::Minerr).value_or(Minerr_);
        Kpgov_   = reader.readNonNegative(P::Kpgov).value_or(Kpgov_);
        Kigov_   = reader.readNonNegative(P::Kigov).value_or(Kigov_);
        Kdgov_   = reader.readNonNegative(P::Kdgov).value_or(Kdgov_);
        Tdgov_   = reader.readNonNegative(P::Tdgov).value_or(Tdgov_);
        Vmax_    = reader.readReal(P::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(P::Vmin).value_or(Vmin_);
        Tact_    = reader.readNonNegative(P::Tact).value_or(Tact_);
        Ropen_   = reader.readNonNegative(P::Ropen).value_or(Ropen_);
        Rclose_  = reader.readReal(P::Rclose).value_or(Rclose_);
        Kturb_   = reader.readNonNegative(P::Kturb).value_or(Kturb_);
        Wfnl_    = reader.readNonNegative(P::Wfnl).value_or(Wfnl_);
        Preg_    = reader.readNonNegative(P::Preg).value_or(Preg_);
        Qbase_   = reader.readNonNegative(P::Qbase).value_or(Qbase_);
        Tb_      = reader.readNonNegative(P::Tb).value_or(Tb_);
        Tc_      = reader.readNonNegative(P::Tc).value_or(Tc_);
        Tfload_  = reader.readNonNegative(P::Tfload).value_or(Tfload_);
        Kpload_  = reader.readNonNegative(P::Kpload).value_or(Kpload_);
        Kiload_  = reader.readNonNegative(P::Kiload).value_or(Kiload_);
        Ldref_   = reader.readReal(P::Ldref).value_or(Ldref_);
        Dm_      = reader.readReal(P::Dm).value_or(Dm_);
        Kimw_    = reader.readNonNegative(P::Kimw).value_or(Kimw_);
        Aset_    = reader.readReal(P::Aset).value_or(Aset_);
        Ka_      = reader.readNonNegative(P::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(P::Ta).value_or(Ta_);
        T_track_ = reader.readNonNegative(P::T_track).value_or(T_track_);
        Tsa_     = reader.readNonNegative(P::Tsa).value_or(Tsa_);
        Tsb_     = reader.readNonNegative(P::Tsb).value_or(Tsb_);

        electrical_feedback_ = Rselect_ == 1;
        valve_feedback_      = Rselect_ == -1;
        governor_feedback_   = Rselect_ == -2;
        const auto gain      = [](RealT numerator, RealT denominator)
        { return denominator > 0 ? numerator / denominator : ZERO<RealT>; };
        governor_tracking_    = gain(Kigov_, Kpgov_);
        governor_integral_    = Kpgov_ == 0 ? Kigov_ : ZERO<RealT>;
        load_tracking_        = gain(Kiload_, Kpload_);
        load_integral_        = Kpload_ == 0 ? Kiload_ : ZERO<RealT>;
        derivative_gain_      = gain(Kdgov_, Tdgov_);
        temperature_lead_     = gain(Tsa_, Tsb_);
        turbine_lead_         = gain(Tc_, Tb_);
        acceleration_gain_    = gain(Ka_, Ta_);
        load_enabled_         = Kpload_ > 0 || Kiload_ > 0;
        acceleration_enabled_ = Ka_ > 0;
        tracking_time_        = acceleration_enabled_ * T_track_;
      }

      template <typename scalar_type, typename index_type>
      void Ggov1<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto PELEC_MEAS = static_cast<size_t>(Ggov1InternalVariables::PELEC_MEAS);
        constexpr auto XD         = static_cast<size_t>(Ggov1InternalVariables::XD);
        constexpr auto XI         = static_cast<size_t>(Ggov1InternalVariables::XI);
        constexpr auto XACT       = static_cast<size_t>(Ggov1InternalVariables::XACT);
        constexpr auto XTURB      = static_cast<size_t>(Ggov1InternalVariables::XTURB);
        constexpr auto XLOAD      = static_cast<size_t>(Ggov1InternalVariables::XLOAD);
        constexpr auto XLDINT     = static_cast<size_t>(Ggov1InternalVariables::XLDINT);
        constexpr auto XMW        = static_cast<size_t>(Ggov1InternalVariables::XMW);
        constexpr auto XACC       = static_cast<size_t>(Ggov1InternalVariables::XACC);
        constexpr auto XTEMP      = static_cast<size_t>(Ggov1InternalVariables::XTEMP);
        constexpr auto FSRN       = static_cast<size_t>(Ggov1InternalVariables::FSRN);
        constexpr auto FSR        = static_cast<size_t>(Ggov1InternalVariables::FSR);
        constexpr auto PMECH      = static_cast<size_t>(Ggov1InternalVariables::PMECH);

        using M = Ggov1MonitorableVariables;
        monitor_->set(M::pelec_meas, [this]
                      { return this->y_.getData()[PELEC_MEAS]; });
        monitor_->set(M::xd, [this]
                      { return this->y_.getData()[XD]; });
        monitor_->set(M::xi, [this]
                      { return this->y_.getData()[XI]; });
        monitor_->set(M::valve, [this]
                      { return this->y_.getData()[XACT]; });
        monitor_->set(M::turbine_ll, [this]
                      { return this->y_.getData()[XTURB]; });
        monitor_->set(M::load_limiter, [this]
                      { return this->y_.getData()[XLOAD]; });
        monitor_->set(M::load_int, [this]
                      { return this->y_.getData()[XLDINT]; });
        monitor_->set(M::mw_control, [this]
                      { return this->y_.getData()[XMW]; });
        monitor_->set(M::accel_control, [this]
                      { return this->y_.getData()[XACC]; });
        monitor_->set(M::temp_ll, [this]
                      { return this->y_.getData()[XTEMP]; });
        monitor_->set(M::fsr, [this]
                      { return this->y_.getData()[FSR]; });
        monitor_->set(M::pmech, [this]
                      { return this->y_.getData()[PMECH]; });
        const auto requests = [this]
        {
          std::array<ScalarT, Utilities::enum_size<Ggov1SignalInputs>()> ws{};
          readSignals(ws.data());
          return fuelRequests(this->y_.getData(), ws.data());
        };
        monitor_->set(M::fsra, [requests]
                      { return requests().acceleration; });
        monitor_->set(M::fsrt, [requests]
                      { return requests().load; });
        monitor_->set(M::fsrn, [this]
                      { return this->y_.getData()[FSRN]; });
      }

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
