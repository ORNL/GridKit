/**
 * @file SystemModelImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EMT system model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/ComponentRegistry.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Build the buses and connect devices by port name.
     * @param[in] data System parameters, models and signal connections.
     * @throws std::invalid_argument for invalid names or connections.
     */
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::SystemModel(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(time_))
    {
      data.checkConnections();

      for (const auto& busdata : data.bus)
      {
        auto bus = std::make_unique<Bus<ScalarT, IdxT>>(busdata);
        buses_by_id_.emplace(busdata.bus_id, bus.get());
        buses_.push_back(std::move(bus));
      }

      // A case can name connectors explicitly or supply just the port IDs.
      for (const auto& signal : data.signals)
      {
        if (signals_.find(signal.signal_id))
        {
          throw std::invalid_argument(std::format("Duplicate signal {}", signal.signal_id));
        }
        signals_.add(signal);
      }
      for (const auto& device : data.device)
      {
        for (const auto& [port, id] : device.signal_outputs)
        {
          if (!signals_.find(id))
          {
            signals_.add({std::to_string(id), id});
          }
        }
      }

      const auto& registry = ComponentRegistry<ScalarT, IdxT>::instance();
      const auto  find_bus = [this](IdxT id)
      { return getBus(id); };
      for (const auto& device : data.device)
      {
        const auto& entry     = registry.at(device.device_class);
        auto        component = entry.create(device, find_bus, signals_);
        const auto  label     = device.label();
        if (!devices_.emplace(label, component.get()).second)
        {
          throw std::invalid_argument(std::format("Duplicate device label '{}'", label));
        }
        component_ids_.push_back(device);
        components_.push_back(std::move(component));
      }
      setSystemBase(data.freq_base, data.va_base);
    }

    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::~SystemModel() = default;

    /**
     * @brief Set the initial values of every bus and device.
     *
     * @param[in] state Operating point by bus number and device ID.
     *
     * @throws std::logic_error if the system is already allocated.
     * @throws std::invalid_argument for a missing or unknown entry.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::applyState(
        const StateData<RealT, IdxT>& state)
    {
      if (this->allocated_)
      {
        throw std::logic_error("Apply the operating point before allocating the system");
      }
      state_rejected_ = true;
      if (state.buses.size() != buses_.size())
      {
        throw std::invalid_argument("A state must contain each bus exactly once");
      }

      for (const auto& bus : buses_)
      {
        const auto it = state.buses.find(bus->busID());
        if (it == state.buses.end())
        {
          throw std::invalid_argument(
              std::format("Missing initial voltage for bus {}", bus->busID()));
        }
        bus->setInitialValues(it->second);
      }

      const DeviceState<RealT> empty;
      size_t                   supplied = 0;
      for (size_t i = 0; i < components_.size(); ++i)
      {
        const auto& identity = component_ids_[i];
        const auto  it       = state.devices.find(identity.disambiguation_string);
        const bool  present  = it != state.devices.end();
        if (present)
        {
          ++supplied;
        }
        try
        {
          components_[i]->setInitialValues(present ? it->second : empty);
        }
        catch (const std::invalid_argument& error)
        {
          throw std::invalid_argument(identity.label() + ": " + error.what());
        }
      }
      if (supplied != state.devices.size())
      {
        throw std::invalid_argument("Unknown device in operating point");
      }
      state_rejected_ = false;
    }

    /**
     * @brief Set an open input in terminal order after allocation.
     * @return Whether any value changed.
     * @throws std::invalid_argument for a connected or unknown port or invalid values.
     */
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::set(
        const std::string& label, const std::string& input, const std::vector<RealT>& values)
    {
      if (!this->allocated_)
      {
        throw std::logic_error("Allocate the system before setting inputs");
      }
      const auto block = getComponent(label)->openInput(input);
      if (!block || block->size != values.size())
      {
        throw std::invalid_argument(std::format("{}: no open input '{}' of size {}", label, input, values.size()));
      }
      if (!std::ranges::all_of(values, [](RealT value)
                               { return std::isfinite(value); }))
      {
        throw std::invalid_argument(std::format("{}: '{}' requires finite values", label, input));
      }
      auto* target = w_.getData() + block->offset;
      if (std::equal(values.begin(), values.end(), target))
      {
        return false;
      }
      std::ranges::copy(values, target);
      w_.setDataUpdated();
      return true;
    }

    /**
     * @brief Set the system bases for all devices.
     * @param[in] freq Base frequency in Hz.
     * @param[in] va Base apparent power in VA.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSystemBase(RealT freq, RealT va)
    {
      ComponentT::setSystemBase(freq, va);
      for (const auto& component : components_)
      {
        component->setSystemBase(freq, va);
      }
    }

    /**
     * @brief Allocate system storage and bind buses and devices to it.
     *
     * @return 0 on success or the first failing model status.
     * @throws std::runtime_error if the model configuration is invalid.
     * @throws std::invalid_argument if a signal does not have exactly one
     * source, of the size of its readers.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::allocate()
    {
      if (!this->verifyAndLog())
      {
        throw std::runtime_error("SystemModel allocation failed");
      }
      computeSize();
      if (const int status = ComponentT::allocate())
      {
        return status;
      }
      if (const int status = bindChildren())
      {
        return status;
      }

      // Every source must have global indices before readers are mapped.
      if (const int status = setIndices())
      {
        return status;
      }
      if (const int status = evaluateJacobian())
      {
        return status;
      }

      if (!monitoring())
      {
        initializeMonitor();
        startMonitor();
      }

      return 0;
    }

    /// Count internal variables, external inputs and current contributions.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::computeSize()
    {
      size_   = 0;
      w_size_ = 0;
      h_size_ = 0;

      for (const auto& bus : buses_)
      {
        size_ += bus->size();
      }
      for (const auto& component : components_)
      {
        size_   += component->size();
        w_size_ += component->inputSize();
        h_size_ += component->couplingSize();
      }
    }

    /**
     * @brief Bind device storage and signal outputs, then bus storage.
     * @return 0 on success or the first failing model status.
     * @post All internal variable and residual indices are available.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::bindChildren()
    {
      csr_jac_.reset();
      IdxT offset   = 0;
      IdxT w_offset = 0;
      IdxT h_offset = 0;
      for (const auto& component : components_)
      {
        if (const int status = component->bind(*this, offset, w_offset, h_offset))
        {
          return status;
        }
        offset   += component->size();
        w_offset += component->inputSize();
        h_offset += component->couplingSize();
      }
      for (const auto& bus : buses_)
      {
        if (const int status = bus->bind(y_,
                                         yp_,
                                         f_,
                                         abs_tol_,
                                         y_indices_,
                                         f_indices_,
                                         offset))
        {
          return status;
        }
        offset += bus->size();
      }
      return 0;
    }

    /**
     * @brief Verify all components are configured correctly
     *
     * Collects every problem reported by the components, each prefixed with
     * the component label.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks SystemModel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks;
      checks.check(!state_rejected_, "Apply a complete operating point after a rejected state");
      checks.check(std::isfinite(this->freq_system_base_)
                       && this->freq_system_base_ > ZERO<RealT>,
                   "freq_base must be finite and positive");
      checks.check(std::isfinite(this->va_system_base_)
                       && this->va_system_base_ > ZERO<RealT>,
                   "va_base must be finite and positive");

      for (const auto& bus : buses_)
      {
        const auto bus_checks = bus->verify();
        for (const auto& error : bus_checks.errors())
        {
          checks.fail(std::format("Bus_{}: {}", bus->busID(), error));
        }
      }
      for (size_t i = 0; i < components_.size(); ++i)
      {
        const auto component_checks = components_[i]->verify();
        for (const auto& error : component_checks.errors())
        {
          checks.fail(std::format("{}: {}", component_ids_[i].label(), error));
        }
      }
      return checks;
    }

    /// Resolve the connected input columns and bus rows after binding all models.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setIndices()
    {
      auto input = w_tag_.begin();
      for (const auto& component : components_)
      {
        const int status = component->setIndices();
        if (status != 0)
        {
          return status;
        }
        const auto& derivatives = component->inputDerivatives();
        input                   = std::copy(derivatives.begin(), derivatives.end(), input);
      }
      w_indices_.setDataUpdated();
      h_indices_.setDataUpdated();
      const auto* w = w_indices_.getData();
      const auto* h = h_indices_.getData();
      for (IdxT i = 0; i < w_size_; ++i)
      {
        if (w[i] != INVALID_INDEX<IdxT> && w[i] >= size_)
        {
          Log::error() << "Invalid input index " << w[i] << '\n';
          return -1;
        }
      }
      for (IdxT i = 0; i < h_size_; ++i)
      {
        if (h[i] >= size_)
        {
          Log::error() << "Invalid current balance for contribution " << i << '\n';
          return -1;
        }
      }
      return 0;
    }

    /**
     * @brief Initialize source variables, gather inputs, then complete the operating point.
     *
     * @return 0 if successful, non-zero if the state is missing or inconsistent.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      pending_openings_.clear();
      updateTime(ZERO<RealT>, ZERO<RealT>);

      for (const auto& bus : buses_)
      {
        if (const int status = bus->initialize())
        {
          Log::error() << "Failed to initialize Bus_" << bus->busID() << '\n';
          return status;
        }
      }
      for (size_t i = 0; i < components_.size(); ++i)
      {
        if (const int status = components_[i]->initialize())
        {
          Log::error() << "Failed to initialize " << component_ids_[i].label() << '\n';
          return status;
        }
      }

      // Publish every output before any device reads a connected input.
      y_.setDataUpdated();
      yp_.setDataUpdated();
      gather();
      for (size_t i = 0; i < components_.size(); ++i)
      {
        if (const int status = components_[i]->initializeFromInputs())
        {
          Log::error() << "Failed to initialize " << component_ids_[i].label() << " from inputs\n";
          return status;
        }
      }
      y_.setDataUpdated();
      yp_.setDataUpdated();
      return checkInitialResidual();
    }

    /**
     * @brief Check that each residual is zero relative to the magnitudes of its terms.
     *
     * A sinusoid counts by its amplitude, so a residual whose terms cross zero
     * keeps its scale. A current balance involving only differential
     * variables and no derivatives also constrains the current slopes.
     * Device equations can depend explicitly on time.
     *
     * @pre Source variables are initialized and inputs have been gathered.
     * @return 0 on success, negative for inconsistent data, or a model error.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::checkInitialResidual()
    {
      if (const int status = assembleResidual())
      {
        return status;
      }
      if (const int status = evaluateCooJacobians())
      {
        return status;
      }

      if (const int status = tagDifferentiable())
      {
        return status;
      }

      const auto*        f     = f_.getData();
      const auto*        y     = y_.getData();
      const auto*        yp    = yp_.getData();
      const RealT        omega = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      std::vector<RealT> scale(size_);
      std::vector<RealT> rate(size_);
      std::vector<bool>  constrains_rate(size_, true);
      for (const auto& component : components_)
      {
        const auto& coo = component->coo();
        for (IdxT i = 0; i < component->nnz(); ++i)
        {
          const IdxT  row     = coo.rows[i];
          const IdxT  column  = coo.columns[i];
          const RealT dfdy    = coo.dfdy[i];
          const RealT dfdyp   = coo.dfdyp[i];
          scale[row]         += std::abs(dfdy) * std::hypot(y[column], yp[column] / omega)
                        + std::abs(dfdyp * yp[column]);
          rate[row] += dfdy * yp[column];
          if (dfdyp != ZERO<RealT> || (dfdy != ZERO<RealT> && !tag_[column]))
          {
            constrains_rate[row] = false;
          }
        }
      }

      const auto negligible = [](RealT value, RealT terms)
      {
        return std::isfinite(terms)
               && std::abs(value) <= INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, terms);
      };
      const auto check_rows = [&](const auto& indices, const std::string& label, bool bus_balance)
      {
        const auto* rows = indices.getData();
        for (IdxT equation = 0; equation < indices.getSize(); ++equation)
        {
          const IdxT row = rows[equation];
          if (!negligible(f[row], scale[row]))
          {
            Log::error() << label << ": inconsistent initial state in equation "
                         << equation + 1 << ", residual " << f[row] << '\n';
            return false;
          }
          if (bus_balance && constrains_rate[row] && !negligible(rate[row] / omega, scale[row]))
          {
            Log::error() << label << ": inconsistent initial derivatives in equation "
                         << equation + 1 << ", residual " << rate[row] << '\n';
            return false;
          }
        }
        return true;
      };
      for (const auto& bus : buses_)
      {
        if (!check_rows(bus->getResidualIndices(), std::format("Bus_{}", bus->busID()), true))
        {
          return -1;
        }
      }
      for (size_t i = 0; i < components_.size(); ++i)
      {
        if (!check_rows(components_[i]->getResidualIndices(), component_ids_[i].label(), false))
        {
          return -1;
        }
      }
      return 0;
    }

    /// Return the monitor that writes the system's outputs.
    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* SystemModel<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /// Let each output select from the buses, then the devices, in case order.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::initializeMonitor()
    {
      for (const auto& bus : buses_)
      {
        monitor_->addMonitor(bus->getMonitor());
      }
      for (const auto& component : components_)
      {
        monitor_->addMonitor(component->getMonitor());
      }
    }

    /**
     * @brief Add an output with its own selection of variables.
     *
     * @param[in] spec Destination and variables to write.
     * @param[in,out] os Stream used when the destination has no file name. It
     * must outlive the monitor.
     * @return 0 on success, negative if the system is already allocated.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::addMonitorSink(
        const Model::MonitorSpec& spec, std::ostream& os)
    {
      if (this->allocated_)
      {
        Log::error() << "Monitor sinks must be added before allocate()\n";
        return -1;
      }
      monitor_->addSink(spec.sink, os, spec.monitors);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::startMonitor()
    {
      monitor_->start();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::stopMonitor()
    {
      monitor_->stop();
    }

    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::monitoring() const
    {
      return !monitor_->empty();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::printMonitoredVariables() const
    {
      monitor_->print();
    }

    /// A variable is differential if a residual depends on its derivative.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      for (const auto& component : components_)
      {
        const auto& coo = component->coo();
        for (IdxT i = 0; i < component->nnz(); ++i)
        {
          if (coo.dfdyp[i] != ZERO<RealT>)
          {
            tag_[coo.columns[i]] = true;
          }
        }
      }

      return 0;
    }

    /**
     * @brief Let each model scale its absolute tolerances.
     * @param[in] rel_tol Relative solver tolerance.
     * @return 0 on success or the first failing model status.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      for (const auto& bus : buses_)
      {
        const int status = bus->setAbsoluteTolerance(rel_tol);
        if (status != 0)
        {
          return status;
        }
      }
      for (const auto& component : components_)
      {
        const int status = component->setAbsoluteTolerance(rel_tol);
        if (status != 0)
        {
          return status;
        }
      }

      return abs_tol_.setDataUpdated();
    }

    /// Read connected inputs. An unconnected input keeps its value.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::gather()
    {
      const auto* y         = y_.getData();
      const auto* yp        = yp_.getData();
      const auto* w_indices = w_indices_.getData();
      auto*       w         = w_.getData();
      for (IdxT j = 0; j < w_size_; ++j)
      {
        if (w_indices[j] == INVALID_INDEX<IdxT>)
        {
          continue;
        }
        if (w_tag_[j])
        {
          w[j] = yp[w_indices[j]];
        }
        else
        {
          w[j] = y[w_indices[j]];
        }
      }
      w_.setDataUpdated();
    }

    /// Add the coupling terms to their residuals.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::scatter()
    {
      const auto* h         = h_.getData();
      const auto* h_indices = h_indices_.getData();
      auto*       f         = f_.getData();
      for (IdxT j = 0; j < h_size_; ++j)
      {
        f[h_indices[j]] += h[j];
      }
    }

    /**
     * @brief Gather inputs, evaluate local equations and sum current injections.
     * @pre All models are bound and their ports mapped.
     * @return 0 on success or the first failing model status.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateResidual()
    {
      gather();
      return assembleResidual();
    }

    /// Evaluate and scatter using the current gathered inputs.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::assembleResidual()
    {
      for (const auto& bus : buses_)
      {
        const int status = bus->evaluateResidual();
        if (status != 0)
        {
          return status;
        }
      }
      for (const auto& component : components_)
      {
        const int status = component->evaluateResidual();
        if (status != 0)
        {
          return status;
        }
      }
      scatter();

      f_.setDataUpdated();
      h_.setDataUpdated();

      return 0;
    }

    /**
     * @brief Update the system and its models for the current solver step.
     * @param[in] t Simulation time in seconds.
     * @param[in] a Jacobian multiplier for derivative terms.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::updateTime(RealT t, RealT a)
    {
      ComponentT::updateTime(t, a);
      for (const auto& bus : buses_)
      {
        bus->updateTime(t, a);
      }
      for (const auto& component : components_)
      {
        component->updateTime(t, a);
      }
    }

    /// Return pointer to a bus
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::BusT*
    SystemModel<scalar_type, index_type>::getBus(IdxT bus_id) const
    {
      const auto it = buses_by_id_.find(bus_id);
      if (it == buses_by_id_.end())
      {
        throw std::invalid_argument(std::format("Unknown bus {}", bus_id));
      }
      return it->second;
    }

    /**
     * @brief Apply all input changes at one time in file order.
     * @param[in] changes Values in terminal order, keyed by device label and input name.
     * @return Whether a jump requires consistent initial conditions.
     * @throws std::invalid_argument for an invalid input or value, before changing any input.
     */
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::set(std::span<const InputChange> changes)
    {
      if (!this->allocated_)
      {
        throw std::logic_error("Allocate the system before setting inputs");
      }

      struct Entry
      {
        IdxT                input;
        RealT               value;
        std::optional<IdxT> current;
      };

      std::vector<Entry> entries;
      for (const auto& [label, input, values] : changes)
      {
        const auto* device = getComponent(label);
        const auto  block  = device->openInput(input);
        if (!block || block->size != values.size())
        {
          throw std::invalid_argument(std::format("{}: no open input '{}' of size {}", label, input, values.size()));
        }
        for (IdxT phase = 0; phase < block->size; ++phase)
        {
          const RealT value = values[phase];
          if (!std::isfinite(value))
          {
            throw std::invalid_argument(std::format("{}: '{}' requires finite values", label, input));
          }
          std::optional<IdxT> current;
          if (block->opening_current)
          {
            if (value != ZERO<RealT> && value != ONE<RealT>)
            {
              throw std::invalid_argument(std::format("{}: '{}' takes 0 or 1", label, input));
            }
            current = device->getVariableIndex(*block->opening_current + phase);
          }
          entries.push_back({block->offset + phase, value, current});
        }
      }

      bool  jump = false;
      auto* w    = w_.getData();
      for (const auto& [input, value, current] : entries)
      {
        const bool opens = current && value == ONE<RealT>;
        if (opens && w[input] == ZERO<RealT> && y_.getData()[*current] != ZERO<RealT>)
        {
          pending_openings_[input] = *current;
          continue;
        }
        pending_openings_.erase(input);
        jump     |= !opens && w[input] != value;
        w[input]  = value;
      }
      w_.setDataUpdated();
      return jump;
    }

    /// One root per phase waiting to open.
    template <typename scalar_type, typename index_type>
    auto SystemModel<scalar_type, index_type>::sizeRoots() -> IdxT
    {
      return static_cast<IdxT>(pending_openings_.size());
    }

    /// Evaluate each waiting current at the solver's trial state.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateRoots(const ScalarT* y, RealT* roots)
    {
      for (const auto& [input, current] : pending_openings_)
      {
        *roots++ = y[current];
      }
      return 0;
    }

    /// Open the phases at their current zeros without changing the continuous state.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::applyRoots(const std::vector<bool>& crossed)
    {
      if (crossed.size() != pending_openings_.size())
      {
        throw std::invalid_argument("Expected one root indicator per pending opening");
      }
      size_t root = 0;
      for (auto it = pending_openings_.begin(); it != pending_openings_.end();)
      {
        if (crossed[root++])
        {
          w_.getData()[it->first] = ONE<RealT>;
          it                      = pending_openings_.erase(it);
        }
        else
        {
          ++it;
        }
      }
      w_.setDataUpdated();
    }

    /// Return pointer to a device by label (device class and ID)
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::ComponentT*
    SystemModel<scalar_type, index_type>::getComponent(const std::string& label) const
    {
      const auto it = devices_.find(label);
      if (it == devices_.end())
      {
        throw std::invalid_argument(std::format("Unknown component {}", label));
      }
      return it->second;
    }
  } // namespace EMT
} // namespace GridKit
