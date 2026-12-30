/**
 * @file LineDistributedImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT distributed line.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <format>
#include <limits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributed.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>
#include <GridKit/Model/EMT/Operators/Shift/Delay/DelayImpl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a polyphase distributed line
     *
     * System sizes:
     * - Number of equations = 4 K + number of memory states
     * - Number of independent variables = 4 K + number of memory states
     */
    template <typename scalar_type, typename index_type>
    LineDistributed<scalar_type, index_type>::LineDistributed(const ModelDataT& data)
      : yc_(Model::ParameterReader(data, "LineDistributed").template read<VectorFitData<RealT, IdxT>>(ModelDataT::Parameters::Yc).value_or(VectorFitData<RealT, IdxT>{}))
    {
      initializeParameters(data);

      IdxT h_states = 0;
      for (const auto& mode : modes_)
      {
        h_states += mode.size();
      }

      iref2_offset_                            = num_conductors_;
      iinc1_offset_                            = iref2_offset_ + num_conductors_;
      iinc2_offset_                            = iinc1_offset_ + num_conductors_;
      y1_offset_                               = iinc2_offset_ + num_conductors_;
      y2_offset_                               = y1_offset_ + yc_.size();
      h1_offset_                               = y2_offset_ + yc_.size();
      h2_offset_                               = h1_offset_ + h_states;
      size_                                    = h2_offset_ + h_states;
      this->w_size_                            = 2 * num_conductors_;
      this->h_size_                            = 2 * num_conductors_;
      this->buses_[LineDistributedBuses::bus1] = {.voltage = 0, .current = 0, .phases = conductors_};
      this->buses_[LineDistributedBuses::bus2] = {.voltage = num_conductors_, .current = num_conductors_, .phases = conductors_};

      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    LineDistributed<scalar_type, index_type>::~LineDistributed() = default;

    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;
      using TransferT     = VectorFitData<RealT, IdxT>;

      const Model::ParameterReader reader(data, "LineDistributed");

      num_phases_     = reader.readInteger(ParameterT::num_phases).value_or(num_phases_);
      num_conductors_ = reader.readInteger(ParameterT::num_conductors).value_or(num_conductors_);
      conductors_     = reader.template read<std::vector<IdxT>>(ParameterT::conductors).value_or(conductors_);
      tau_            = reader.readReals(ParameterT::tau).value_or(tau_);

      const auto check = [this](const TransferT& transfer)
      {
        stable_ = stable_
                  && std::ranges::all_of(transfer.poles, [](const Pair<RealT>& pole)
                                         { return pole[0] < ZERO<RealT>; })
                  && std::ranges::all_of(transfer.E, [](const std::vector<RealT>& row)
                                         { return std::ranges::all_of(row, [](RealT entry)
                                                                      { return entry == ZERO<RealT>; }); });
      };
      check(reader.template read<TransferT>(ParameterT::Yc).value_or(TransferT{}));
      for (const TransferT& mode : reader.template read<std::vector<TransferT>>(ParameterT::H).value_or(std::vector<TransferT>{}))
      {
        check(mode);
        modes_.emplace_back(mode);
      }
      for (const RealT tau : tau_)
      {
        delays1_.emplace_back(tau, num_conductors_);
        delays2_.emplace_back(tau, num_conductors_);
      }

      if (!data.initial_values.empty())
      {
        i_ref1_ = requireInitialValue(data, InitialValueT::i_ref1, num_conductors_);
        i_ref2_ = requireInitialValue(data, InitialValueT::i_ref2, num_conductors_);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineDistributed<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LineDistributed");
      bus_ports_.verify(checks, {num_phases_, num_phases_});
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(num_conductors_ > 0, "Number of conductors must be positive");
      checks.check(conductors_.size() == num_conductors_ && std::ranges::all_of(conductors_, [this](IdxT phase)
                                                                                { return phase >= 1 && phase <= num_phases_; }),
                   "conductors must have one phase, from 1 to num_phases, per conductor");
      for (IdxT phase = 1; phase <= num_phases_; ++phase)
      {
        checks.check(std::ranges::find(conductors_, phase) != conductors_.end(), std::format("Phase {} must have a conductor", phase));
      }
      checks.check(!modes_.empty() && tau_.size() == modes_.size(), "tau and H must have one entry per mode");
      checks.check(std::ranges::all_of(tau_, [](RealT tau)
                                       { return tau > ZERO<RealT>; }),
                   "tau must be positive");
      checks.check(stable_, "Yc and H must have poles with negative real parts and no coefficient E");

      const auto check = [&](const VectorFitT& transfer, const char* name)
      {
        checks.check(transfer.numOutputs() == num_conductors_ && transfer.numInputs() == num_conductors_, std::format("{} must have one row and column per conductor", name));
        const auto transfer_checks = transfer.verify();
        for (const auto& error : transfer_checks.errors())
        {
          checks.fail(error);
        }
      };
      check(yc_, "Characteristic admittance Yc");
      for (const auto& mode : modes_)
      {
        check(mode, "Propagation H");
      }
      return checks;
    }

    /**
     * @brief Initialize the memory states from the reflected currents and the
     *        bus voltages, and start the delays.
     *
     * The incident currents are the reflected currents of the other terminal
     * after the propagation, as if the waveforms had no beginning.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::initialize()
    {
      const auto v1 = bus_ports_[LineDistributedBuses::bus1].initialVoltage(conductors_);
      const auto v2 = bus_ports_[LineDistributedBuses::bus2].initialVoltage(conductors_);

      InitialValue<RealT> y1;
      InitialValue<RealT> y2;
      InitialValue<RealT> current;
      if (this->initializeVariables(iref1_offset_, num_conductors_, i_ref1_) != 0
          || this->initializeVariables(iref2_offset_, num_conductors_, i_ref2_) != 0
          || yc_.initialize(v1, y1, current) != 0
          || yc_.initialize(v2, y2, current) != 0
          || this->initializeVariables(y1_offset_, yc_.size(), y1) != 0
          || this->initializeVariables(y2_offset_, yc_.size(), y2) != 0)
      {
        return 1;
      }

      const auto propagate = [this](const InitialValue<RealT>& sent, std::vector<DelayT>& delays, IdxT h, IdxT iinc)
      {
        InitialValue<RealT> incident{sent.omega, std::vector<Pair<RealT>>(num_conductors_)};
        for (size_t mode = 0; mode < modes_.size(); ++mode)
        {
          InitialValue<RealT> states;
          InitialValue<RealT> output;
          if (modes_[mode].initialize(sent, states, output) != 0
              || this->initializeVariables(h, modes_[mode].size(), states) != 0)
          {
            return 1;
          }
          const auto arrived = delays[mode].initialize(output);
          for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
          {
            incident.values[conductor][0] += arrived.values[conductor][0];
            incident.values[conductor][1] += arrived.values[conductor][1];
          }
          h += modes_[mode].size();
        }
        return this->initializeVariables(iinc, num_conductors_, incident);
      };
      if (propagate(i_ref2_, delays1_, h1_offset_, iinc1_offset_) != 0
          || propagate(i_ref1_, delays2_, h2_offset_, iinc2_offset_) != 0)
      {
        return 1;
      }
      return 0;
    }

    /**
     * @brief Set the current tolerances at each terminal to `rel_tol` times
     *        the system power base over its base voltage, and scale the memory
     *        states by the tolerances of their inputs.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v1_base = bus_ports_[LineDistributedBuses::bus1].baseVoltage();
      const RealT v2_base = bus_ports_[LineDistributedBuses::bus2].baseVoltage();
      auto*       abs_tol = abs_tol_.getData();

      const std::vector<RealT> v1(num_conductors_, rel_tol * v1_base);
      const std::vector<RealT> v2(num_conductors_, rel_tol * v2_base);
      std::fill_n(abs_tol + iref1_offset_, num_conductors_, rel_tol * this->va_system_base_ / v1_base);
      std::fill_n(abs_tol + iref2_offset_, num_conductors_, rel_tol * this->va_system_base_ / v2_base);
      std::fill_n(abs_tol + iinc1_offset_, num_conductors_, rel_tol * this->va_system_base_ / v1_base);
      std::fill_n(abs_tol + iinc2_offset_, num_conductors_, rel_tol * this->va_system_base_ / v2_base);
      yc_.setAbsoluteTolerance(v1.data(), abs_tol + y1_offset_);
      yc_.setAbsoluteTolerance(v2.data(), abs_tol + y2_offset_);
      setHistoryTolerance(rel_tol, ZERO<RealT>);

      IdxT h = 0;
      for (const auto& mode : modes_)
      {
        mode.setAbsoluteTolerance(abs_tol + iref2_offset_, abs_tol + h1_offset_ + h);
        mode.setAbsoluteTolerance(abs_tol + iref1_offset_, abs_tol + h2_offset_ + h);
        h += mode.size();
      }
      return 0;
    }

    /**
     * @brief Internal residual
     *
     * The waves at each terminal, then the memory states of the characteristic
     * admittance and of the propagation toward it.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int LineDistributed<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      // Derivative of an input, which the coefficients `E` of zero ignore
      const std::vector<value_type> unused(num_conductors_);
      std::vector<RealT>            known(num_conductors_);
      std::vector<value_type>       present(num_conductors_);

      const auto terminal = [&](IdxT iref, IdxT iinc, IdxT y_states, IdxT h, const value_type* v, const value_type* sent, const std::vector<DelayT>& delays)
      {
        for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
        {
          f[iref + conductor] = -HALF<RealT> * (y[iref + conductor] + y[iinc + conductor]);
          f[iinc + conductor] = -y[iinc + conductor];
        }
        yc_.evaluate(y + y_states, yp + y_states, v, unused.data(), f + y_states, f + iref);

        for (size_t mode = 0; mode < modes_.size(); ++mode)
        {
          // A step longer than the travel time reads the present value, too
          std::ranges::fill(present, value_type{});
          modes_[mode].evaluate(y + h, yp + h, sent, unused.data(), f + h, present.data());
          const RealT weight = delays[mode].read(time_, known);
          for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
          {
            f[iinc + conductor] += known[conductor] + weight * present[conductor];
          }
          h += modes_[mode].size();
        }
      };
      terminal(iref1_offset_, iinc1_offset_, y1_offset_, h1_offset_, w, y + iref2_offset_, delays1_);
      terminal(iref2_offset_, iinc2_offset_, y2_offset_, h2_offset_, w + num_conductors_, y + iref1_offset_, delays2_);
      return 0;
    }

    /// Coupling residual, half the difference of the waves of each conductor
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int LineDistributed<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        h[conductor]                   = HALF<RealT> * (y[iinc1_offset_ + conductor] - y[iref1_offset_ + conductor]);
        h[num_conductors_ + conductor] = HALF<RealT> * (y[iinc2_offset_ + conductor] - y[iref2_offset_ + conductor]);
      }
      return 0;
    }

    /// The delays need the solution at every accepted step.
    template <typename scalar_type, typename index_type>
    bool LineDistributed<scalar_type, index_type>::hasHistory() const
    {
      return true;
    }

    /// A mode arriving at one terminal carries the reflected current of the other.
    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::setHistoryTolerance(RealT rel_tol, RealT abs_tol)
    {
      const RealT sent1 = abs_tol > ZERO<RealT> ? abs_tol : abs_tol_.getData()[iref1_offset_];
      const RealT sent2 = abs_tol > ZERO<RealT> ? abs_tol : abs_tol_.getData()[iref2_offset_];
      for (size_t mode = 0; mode < modes_.size(); ++mode)
      {
        delays1_[mode].setTolerance(rel_tol, sent2);
        delays2_[mode].setTolerance(rel_tol, sent1);
      }
    }

    /// Add the current that each mode sends at an accepted step to its delay.
    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::acceptStep(RealT t, bool restart)
    {
      const auto*              y = y_.getData();
      const std::vector<RealT> unused(num_conductors_);
      std::vector<RealT>       value(num_conductors_);

      const auto accept = [&](std::vector<DelayT>& delays, IdxT h, IdxT sent)
      {
        for (size_t mode = 0; mode < modes_.size(); ++mode)
        {
          std::ranges::fill(value, ZERO<RealT>);
          modes_[mode].output(y + h, y + sent, unused.data(), value.data());
          delays[mode].accept(t, restart, value);
          h += modes_[mode].size();
        }
      };
      accept(delays1_, h1_offset_, iref2_offset_);
      accept(delays2_, h2_offset_, iref1_offset_);
    }

    /// Next time at which an incident current jumps or turns
    template <typename scalar_type, typename index_type>
    typename LineDistributed<scalar_type, index_type>::RealT LineDistributed<scalar_type, index_type>::nextArrival() const
    {
      RealT t = std::numeric_limits<RealT>::infinity();
      for (size_t mode = 0; mode < modes_.size(); ++mode)
      {
        t = std::min({t, delays1_[mode].nextArrival(), delays2_[mode].nextArrival()});
      }
      return t;
    }

    /// Apply the arrivals at `t`, and return whether an incident current jumps.
    template <typename scalar_type, typename index_type>
    bool LineDistributed<scalar_type, index_type>::applyArrival(RealT t)
    {
      bool jump = false;
      for (size_t mode = 0; mode < modes_.size(); ++mode)
      {
        jump = delays1_[mode].applyArrival(t) || jump;
        jump = delays2_[mode].applyArrival(t) || jump;
      }
      return jump;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LineDistributed<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i_ref1, num_conductors_, [this](IdxT conductor)
                    { return y_.getData()[iref1_offset_ + conductor]; });
      monitor_->set(VariableT::i_ref2, num_conductors_, [this](IdxT conductor)
                    { return y_.getData()[iref2_offset_ + conductor]; });
      monitor_->set(VariableT::i_inc1, num_conductors_, [this](IdxT conductor)
                    { return y_.getData()[iinc1_offset_ + conductor]; });
      monitor_->set(VariableT::i_inc2, num_conductors_, [this](IdxT conductor)
                    { return y_.getData()[iinc2_offset_ + conductor]; });
    }
  } // namespace EMT
} // namespace GridKit
