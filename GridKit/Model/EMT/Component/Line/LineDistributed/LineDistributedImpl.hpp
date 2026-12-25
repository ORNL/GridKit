/**
 * @file LineDistributedImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT distributed line.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <format>
#include <limits>
#include <new>
#include <type_traits>
#include <vector>

#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributed.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Size the waves and the memory states at each terminal.
     *
     * @param[in] data Phases, conductors, characteristic admittance and propagation.
     *
     * @throws std::bad_alloc if the delayed values cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    LineDistributed<scalar_type, index_type>::LineDistributed(const ModelDataT& data)
      : checks_(checkData(data)),
        yc_(phaseAdmittance(data)),
        num_phases_(data.N),
        num_conductors_(data.K)
    {
      for (const IdxT phase : data.conductors)
      {
        c_.push_back(phase - 1);
      }
      IdxT h_size = 0;
      for (const auto& mode : data.H)
      {
        h_size += h_.emplace_back(mode.H).size();
        for (Terminal& terminal : terminals_)
        {
          terminal.delays.emplace_back(mode.tau, data.K);
        }
      }

      const IdxT K = num_conductors_;
      this->setLayout({K, K, K, K, yc_.size(), yc_.size(), h_size, h_size}, {num_phases_, num_phases_}, {});
      for (Terminal& terminal : terminals_)
      {
        terminal.bus_offset   = this->busOffset(terminal.bus);
        terminal.i_ref_offset = this->offset(terminal.i_ref);
        terminal.i_inc_offset = this->offset(terminal.i_inc);
        terminal.y_offset     = this->offset(terminal.y);
        terminal.h_offset     = this->offset(terminal.h);
        if (terminal.weight.resize(h_.size()) != 0 || terminal.known.resize(K) != 0)
        {
          throw std::bad_alloc{};
        }
      }
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /**
     * @brief Check the conductor assignments, the operator dimensions, and
     *        that the operators are stable and proper.
     *
     * @param[in] data Data of the line.
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineDistributed<scalar_type, index_type>::checkData(const ModelDataT& data)
    {
      Model::ConfigurationChecks checks("LineDistributed");
      checks.check(data.N > 0, "Number of phases must be positive");
      checks.check(data.K > 0, "Number of conductors must be positive");
      checks.check(data.conductors.size() == data.K, "Specify one phase per conductor");
      checks.check(!data.H.empty(), "Propagation H must have at least one mode");

      bool              named = true;
      std::vector<bool> covered(data.N, false);
      for (const IdxT phase : data.conductors)
      {
        if (phase > 0 && phase <= data.N)
        {
          covered[phase - 1] = true;
        }
        else
        {
          named = false;
        }
      }
      checks.check(named, "Each conductor must reference a valid phase, numbered from 1");
      checks.check(std::ranges::all_of(covered, [](bool phase)
                                       { return phase; }),
                   "Every phase must have a conductor");

      const auto check = [&](const VectorFitData<RealT, IdxT>& parameter, std::string_view name)
      {
        const VectorFitT transfer(parameter);
        checks.check(transfer.numOutputs() == data.K && transfer.numInputs() == data.K, std::format("{} must have one row and column per conductor", name));
        checks.check(std::ranges::all_of(parameter.poles, [](const Pair<RealT>& pole)
                                         { return pole[0] < ZERO<RealT>; }),
                     std::format("{} must have stable poles", name));
        for (IdxT input = 0; input < transfer.numInputs(); ++input)
        {
          checks.check(!transfer.usesDerivative(input), std::format("{} must be proper, without E", name));
        }
        const auto transfer_checks = transfer.verify();
        for (const auto& error : transfer_checks.errors())
        {
          checks.fail(error);
        }
      };
      check(data.Yc, "Characteristic admittance Yc");
      for (const auto& mode : data.H)
      {
        checks.check(mode.tau > ZERO<RealT>, "Travel time tau must be positive");
        check(mode.H, "Propagation H");
      }
      return checks;
    }

    /**
     * @brief Characteristic admittance from the phase voltages to the
     *        conductor currents.
     *
     * The conductors of a phase share its voltage, so their columns add.
     *
     * @param[in] data Data of the line.
     * @return `Yc` with one column per phase, empty if a check failed.
     *
     * @pre `checks_` contains the checks of `data`.
     */
    template <typename scalar_type, typename index_type>
    VectorFitData<typename LineDistributed<scalar_type, index_type>::RealT, index_type> LineDistributed<scalar_type, index_type>::phaseAdmittance(const ModelDataT& data) const
    {
      VectorFitData<RealT, IdxT> yc;
      if (!checks_.passed())
      {
        return yc;
      }

      yc.poles = data.Yc.poles;
      yc.D.assign(data.K, std::vector<RealT>(data.N));
      yc.residues.assign(data.K, std::vector(data.N, std::vector<Pair<RealT>>(yc.poles.size())));
      for (IdxT row = 0; row < data.K; ++row)
      {
        for (IdxT column = 0; column < data.K; ++column)
        {
          const IdxT phase = data.conductors[column] - 1;
          if (!data.Yc.D.empty())
          {
            yc.D[row][phase] += data.Yc.D[row][column];
          }
          for (size_t pole = 0; pole < yc.poles.size(); ++pole)
          {
            yc.residues[row][phase][pole][0] += data.Yc.residues[row][column][pole][0];
            yc.residues[row][phase][pole][1] += data.Yc.residues[row][column][pole][1];
          }
        }
      }
      return yc;
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i_ref1, InternalVariablesT::i_ref1);
      this->setMonitor(MonitorableVariablesT::i_ref2, InternalVariablesT::i_ref2);
      this->setMonitor(MonitorableVariablesT::i_inc1, InternalVariablesT::i_inc1);
      this->setMonitor(MonitorableVariablesT::i_inc2, InternalVariablesT::i_inc2);
    }

    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      terminals_[0].reflected = requireInitialValue(data, ModelDataT::InitialValues::i_ref1, num_conductors_);
      terminals_[1].reflected = requireInitialValue(data, ModelDataT::InitialValues::i_ref2, num_conductors_);
    }

    /**
     * @brief Check the conductor assignments and the operators.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineDistributed<scalar_type, index_type>::verify() const
    {
      return checks_;
    }

    /**
     * @brief Initialize the terminals, whose reflected currents are the input
     *        of the delays before the initial time.
     *
     * @return 0 on success, 1 if the waves and the bus voltages disagree.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::initialize()
    {
      read_time_.reset();
      for (Terminal& terminal : terminals_)
      {
        if (initialize(terminal, other(terminal)) != 0)
        {
          return 1;
        }
      }
      return 0;
    }

    /**
     * @brief Initialize the waves, the memory states and the delays of a
     *        terminal, and check the waves against the characteristic current.
     *
     * @param[in,out] terminal Terminal of the line.
     * @param[in] other The other terminal, whose reflected current arrives.
     * @return 0 on success, 1 if the waves and the bus voltage disagree.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::initialize(Terminal& terminal, const Terminal& other)
    {
      InitialValue<RealT> states;
      InitialValue<RealT> characteristic;
      if (terminal.reflected.initialize(this->y(terminal.i_ref), this->yp(terminal.i_ref)) != 0
          || yc_.initialize(this->connectedBus(terminal.bus).initialVoltage(), states, characteristic) != 0
          || states.initialize(this->y(terminal.y), this->yp(terminal.y)) != 0)
      {
        return 1;
      }

      IdxT first              = 0;
      terminal.incident.omega = other.reflected.omega;
      terminal.incident.values.assign(num_conductors_, {});
      for (size_t mode = 0; mode < h_.size(); ++mode)
      {
        InitialValue<RealT> sent;
        if (h_[mode].initialize(other.reflected, states, sent) != 0
            || states.initialize(this->y(terminal.h).subspan(first, h_[mode].size()), this->yp(terminal.h).subspan(first, h_[mode].size())) != 0)
        {
          return 1;
        }
        const auto arrived = terminal.delays[mode].initialize(sent);
        for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
        {
          terminal.incident.values[conductor] += arrived.values[conductor];
        }
        first += h_[mode].size();
      }
      if (terminal.incident.initialize(this->y(terminal.i_inc), this->yp(terminal.i_inc)) != 0)
      {
        return 1;
      }

      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        // Constants and sinusoids balance separately
        std::complex<RealT> dc{};
        std::complex<RealT> ac{};
        RealT               scale = ONE<RealT>;
        const auto          add   = [&](std::complex<RealT> value, RealT omega)
        {
          auto* sum = &dc;
          if (omega > ZERO<RealT>)
          {
            sum = &ac;
          }
          *sum  += value;
          scale  = std::max(scale, std::abs(value));
        };
        add(terminal.reflected.values[conductor], terminal.reflected.omega);
        add(terminal.incident.values[conductor], terminal.incident.omega);
        add(-TWO<RealT> * characteristic.values[conductor], characteristic.omega);
        if (!(std::max(std::abs(dc), std::abs(ac)) <= INITIAL_STATE_TOLERANCE<RealT> * scale))
        {
          Log::error() << this->id() << ": inconsistent reflected current on conductor " << conductor + 1 << '\n';
          return 1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto setScale = [&](const VectorFitT& transfer, InternalVariablesT variable, IdxT first, const InitialValue<RealT>& input)
      {
        const auto scale = transfer.residualScale(this->y(variable).data() + first, this->yp(variable).data() + first, input);
        const IdxT row   = this->residualIndex(variable) + first;
        for (IdxT entry = 0; entry < scale.size(); ++entry)
        {
          state[row + entry].scale = scale[entry];
        }
      };

      for (const Terminal& terminal : terminals_)
      {
        const auto& bus = this->connectedBus(terminal.bus);
        for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
        {
          const auto  reflected = terminal.reflected.values[conductor];
          const auto  incident  = terminal.incident.values[conductor];
          const RealT scale     = std::abs(reflected) + std::abs(incident);

          state[this->residualIndex(terminal.i_ref) + conductor].scale = scale;
          state[this->residualIndex(terminal.i_inc) + conductor].scale = scale;
          state[bus.balance() + c_[conductor]].addCurrent(HALF<RealT> * incident, terminal.incident.omega);
          state[bus.balance() + c_[conductor]].addCurrent(-HALF<RealT> * reflected, terminal.reflected.omega);
        }

        setScale(yc_, terminal.y, 0, bus.initialVoltage());
        IdxT first = 0;
        for (const VectorFitT& mode : h_)
        {
          setScale(mode, terminal.h, first, other(terminal).reflected);
          first += mode.size();
        }
      }
      return 0;
    }

    /**
     * @brief Tag the memory states.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(this->tag_.begin() + static_cast<std::ptrdiff_t>(this->offset(InternalVariablesT::y1)), this->tag_.end(), true);
      return 0;
    }

    /**
     * @brief Set the current tolerances at each terminal to `rel_tol` times
     *        the system power base over its base voltage, and scale the memory
     *        states by the tolerances of their voltages and currents.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this line.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      for (const Terminal& terminal : terminals_)
      {
        const RealT v_base = this->connectedBus(terminal.bus).baseVoltage();
        std::ranges::fill(this->absoluteTolerance(terminal.i_ref), rel_tol * this->va_system_base_ / v_base);
        std::ranges::fill(this->absoluteTolerance(terminal.i_inc), rel_tol * this->va_system_base_ / v_base);

        const std::vector<RealT> v(num_phases_, rel_tol * v_base);
        yc_.setAbsoluteTolerance(v.data(), this->absoluteTolerance(terminal.y).data());
      }
      for (const Terminal& terminal : terminals_)
      {
        RealT* tolerance = this->absoluteTolerance(terminal.h).data();
        for (const VectorFitT& mode : h_)
        {
          mode.setAbsoluteTolerance(this->absoluteTolerance(other(terminal).i_ref).data(), tolerance);
          tolerance += mode.size();
        }
      }
      return 0;
    }

    /// The delays need the solution at every accepted step.
    template <typename scalar_type, typename index_type>
    bool LineDistributed<scalar_type, index_type>::hasHistory() const
    {
      return true;
    }

    /**
     * @brief Add the current that each mode sends at an accepted step to its delay.
     *
     * @param[in] t Time of the step.
     * @param[in] restart Whether the integration restarts at `t`.
     *
     * @pre The system vectors contain the solution at `t`.
     */
    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::acceptStep(RealT t, bool restart)
    {
      const auto*              y  = this->y_.getData();
      const auto*              yp = this->yp_.getData();
      const std::vector<RealT> unused(num_conductors_);
      std::vector<RealT>       value(num_conductors_);
      std::vector<RealT>       slope(num_conductors_);
      for (Terminal& terminal : terminals_)
      {
        const IdxT i_ref = other(terminal).i_ref_offset;
        IdxT       h     = terminal.h_offset;
        for (size_t mode = 0; mode < h_.size(); ++mode)
        {
          std::ranges::fill(value, ZERO<RealT>);
          std::ranges::fill(slope, ZERO<RealT>);
          h_[mode].output(y + h, y + i_ref, unused.data(), value.data());
          h_[mode].output(yp + h, yp + i_ref, unused.data(), slope.data());
          terminal.delays[mode].accept(t, restart, value, slope);
          h += h_[mode].size();
        }
      }
      read_time_.reset();
    }

    /// Next time at which an incident current jumps or turns
    template <typename scalar_type, typename index_type>
    typename LineDistributed<scalar_type, index_type>::RealT LineDistributed<scalar_type, index_type>::nextArrival() const
    {
      RealT t = std::numeric_limits<RealT>::infinity();
      for (const Terminal& terminal : terminals_)
      {
        for (const DelayT& delay : terminal.delays)
        {
          t = std::min(t, delay.nextArrival());
        }
      }
      return t;
    }

    /// Apply the arrivals at `t`, and return whether an incident current jumps
    template <typename scalar_type, typename index_type>
    bool LineDistributed<scalar_type, index_type>::applyArrival(RealT t)
    {
      bool jump = false;
      for (Terminal& terminal : terminals_)
      {
        for (DelayT& delay : terminal.delays)
        {
          jump = delay.applyArrival(t) || jump;
        }
      }
      read_time_.reset();
      return jump;
    }

    /// Read the delays at the current time, once for the residual and the Jacobian
    template <typename scalar_type, typename index_type>
    void LineDistributed<scalar_type, index_type>::readDelays()
    {
      if (read_time_ == this->time())
      {
        return;
      }
      std::vector<RealT> known(num_conductors_);
      for (Terminal& terminal : terminals_)
      {
        auto* weight = terminal.weight.getData();
        auto* sum    = terminal.known.getData();
        std::fill_n(sum, num_conductors_, ZERO<RealT>);
        for (size_t mode = 0; mode < h_.size(); ++mode)
        {
          weight[mode] = terminal.delays[mode].read(this->time(), known);
          for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
          {
            sum[conductor] += known[conductor];
          }
        }
      }
      read_time_ = this->time();
    }

    /**
     * @brief Write the residuals of the waves and of the memory states.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, at the offsets of each terminal.
     * @param[in] w External values, the bus voltages.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     *
     * @pre `readDelays` has read the delays at the current time.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineDistributed<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      const std::vector<T> unused(std::max(num_phases_, num_conductors_));
      for (const Terminal& terminal : terminals_)
      {
        const T*    i_ref  = y + terminal.i_ref_offset;
        const T*    i_inc  = y + terminal.i_inc_offset;
        const T*    sent   = y + other(terminal).i_ref_offset;
        const T*    v      = w + terminal.bus_offset;
        const auto* known  = terminal.known.getData();
        const auto* weight = terminal.weight.getData();
        for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
        {
          f[terminal.i_ref_offset + conductor] = -HALF<RealT> * (i_ref[conductor] + i_inc[conductor]);
          f[terminal.i_inc_offset + conductor] = -i_inc[conductor] + known[conductor];
        }
        yc_.output(y + terminal.y_offset, v, unused.data(), f + terminal.i_ref_offset);
        yc_.stateResidual(y + terminal.y_offset, yp + terminal.y_offset, v, f + terminal.y_offset);

        IdxT h = terminal.h_offset;
        for (size_t mode = 0; mode < h_.size(); ++mode)
        {
          h_[mode].stateResidual(y + h, yp + h, sent, f + h);

          // The partials keep the entries of a zero weight, since the pattern does not change
          if (!std::is_same_v<T, RealT> || weight[mode] != ZERO<RealT>)
          {
            std::vector<T> present(num_conductors_);
            h_[mode].output(y + h, sent, unused.data(), present.data());
            for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
            {
              f[terminal.i_inc_offset + conductor] += weight[mode] * present[conductor];
            }
          }
          h += h_[mode].size();
        }
      }
    }

    /**
     * @brief Add half the difference of the waves of each conductor, its
     *        current into the bus, to the residuals of the bus voltages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, at the offsets of each terminal.
     * @param[in] yp,w,wp Unused.
     * @param[in,out] f External residuals, those of the buses.
     *
     * @pre The residuals at the buses are zero on entry.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineDistributed<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      for (const Terminal& terminal : terminals_)
      {
        for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
        {
          f[terminal.bus_offset + c_[conductor]] += HALF<RealT> * (y[terminal.i_inc_offset + conductor] - y[terminal.i_ref_offset + conductor]);
        }
      }
    }
  } // namespace EMT
} // namespace GridKit
