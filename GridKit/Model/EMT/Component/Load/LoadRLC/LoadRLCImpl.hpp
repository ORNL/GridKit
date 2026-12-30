/**
 * @file LoadRLCImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT parallel RLC load.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a polyphase parallel RLC load
     *
     * System sizes:
     * - Number of equations = N with inductors, otherwise 0
     * - Number of independent variables = N with inductors, otherwise 0
     */
    template <typename scalar_type, typename index_type>
    LoadRLC<scalar_type, index_type>::LoadRLC(const ModelDataT& data)
    {
      initializeParameters(data);

      size_         = L_.size();
      dv_offset_    = num_phases_;
      this->w_size_ = dv_offset_ + C_.size();
      this->h_size_ = num_phases_;

      auto& bus   = this->buses_[LoadRLCBuses::bus];
      bus.voltage = v_offset_;
      bus.current = i_offset_;
      if (!C_.empty())
      {
        bus.derivative = dv_offset_;
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    LoadRLC<scalar_type, index_type>::~LoadRLC() = default;

    template <typename scalar_type, typename index_type>
    void LoadRLC<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "LoadRLC");

      num_phases_ = reader.readInteger(ParameterT::num_phases).value_or(num_phases_);
      R_          = reader.readReals(ParameterT::R).value_or(R_);
      L_          = reader.readReals(ParameterT::L).value_or(L_);
      C_          = reader.readReals(ParameterT::C).value_or(C_);

      if (!data.initial_values.empty())
      {
        i_ = requireInitialValue(data, InitialValueT::i, num_phases_);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadRLC<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadRLC");
      bus_ports_.verify(checks, {num_phases_});
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      for (const auto* branch : {&R_, &L_, &C_})
      {
        checks.check(branch->empty() || branch->size() == num_phases_, "R, L and C must each have one value per phase or be omitted");
        checks.check(std::ranges::all_of(*branch, [](RealT value)
                                         { return value > ZERO<RealT>; }),
                     "Resistances, inductances and capacitances must be positive");
      }
      return checks;
    }

    /**
     * @brief Check the terminal current and recover the inductor current.
     * @return 0 on success, negative for missing or inconsistent waveforms.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::initialize()
    {
      const auto v = bus_ports_[LoadRLCBuses::bus].initialVoltage();
      if (v.values.size() != num_phases_ || i_.values.size() != num_phases_)
      {
        Log::error() << "LoadRLC: missing initial voltage or current\n";
        return -1;
      }

      // At DC the inductor holds the supplied current at zero terminal voltage.
      if (!L_.empty() && v.omega == ZERO<RealT>)
      {
        if (i_.omega != ZERO<RealT> || std::ranges::any_of(v.values, [](const auto& value)
                                                           { return magnitude(value) > INITIAL_STATE_TOLERANCE<RealT>; }))
        {
          Log::error() << "LoadRLC: a DC inductor requires zero voltage and constant current\n";
          return -1;
        }
        return this->initializeVariables(i_l_offset_, num_phases_, i_);
      }

      InitialValue<RealT> total{v.omega, std::vector<Pair<RealT>>(num_phases_)};
      InitialValue<RealT> i_l{v.omega, std::vector<Pair<RealT>>(L_.size())};
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const auto [re, im] = v.values[phase];
        auto& sum           = total.values[phase];
        if (!R_.empty())
        {
          sum = {-re / R_[phase], -im / R_[phase]};
        }
        if (!C_.empty())
        {
          sum[0] += C_[phase] * v.omega * im;
          sum[1] -= C_[phase] * v.omega * re;
        }
        if (!L_.empty())
        {
          const RealT x      = v.omega * L_[phase];
          i_l.values[phase]  = {-im / x, re / x};
          sum[0]            += i_l.values[phase][0];
          sum[1]            += i_l.values[phase][1];
        }
      }
      if (!total.matches(i_))
      {
        Log::error() << "LoadRLC: the supplied current must equal the sum of the branch currents\n";
        return -1;
      }
      return L_.empty() ? 0 : this->initializeVariables(i_l_offset_, num_phases_, i_l);
    }

    /// Set the tolerances to `rel_tol` times the system power base over the bus base voltage.
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto& bus = bus_ports_[LoadRLCBuses::bus];
      return abs_tol_.setToConst(rel_tol * this->va_system_base_ / bus.baseVoltage());
    }

    /// Internal residual, the voltage across each inductor
    template <typename scalar_type, typename index_type>
    template <typename T>
    int LoadRLC<scalar_type, index_type>::evaluateInternalResidual(
        [[maybe_unused]] const T* y, const T* yp, const T* w, T* f) const
    {
      for (IdxT phase = 0; phase < size_; ++phase)
      {
        f[i_l_offset_ + phase] = -L_[phase] * yp[i_l_offset_ + phase] - w[v_offset_ + phase];
      }
      return 0;
    }

    /// Current injected by one phase of the parallel branches.
    template <typename scalar_type, typename index_type>
    template <typename T>
    T LoadRLC<scalar_type, index_type>::current(IdxT phase, const T* y, T voltage, T derivative) const
    {
      T i{ZERO<RealT>};
      if (!R_.empty())
      {
        i -= voltage / R_[phase];
      }
      if (!L_.empty())
      {
        i += y[i_l_offset_ + phase];
      }
      if (!C_.empty())
      {
        i -= C_[phase] * derivative;
      }
      return i;
    }

    /// Inject each phase current into its bus balance.
    template <typename scalar_type, typename index_type>
    template <typename T>
    int LoadRLC<scalar_type, index_type>::evaluateCouplingResidual(
        const T* y, const T*, const T* w, T* h) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const T dv           = C_.empty() ? T{ZERO<RealT>} : w[dv_offset_ + phase];
        h[i_offset_ + phase] = current(phase, y, w[v_offset_ + phase], dv);
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LoadRLC<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void LoadRLC<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::i_l, size_, [this](IdxT phase)
                    { return y_.getData()[i_l_offset_ + phase]; });
      monitor_->set(Variable::i, num_phases_, [this](IdxT phase)
                    {
                      const auto& bus = bus_ports_[LoadRLCBuses::bus];
                      return current(phase, y_.getData(), bus.voltage(phase), bus.voltageDerivative(phase)); });
    }
  } // namespace EMT
} // namespace GridKit
