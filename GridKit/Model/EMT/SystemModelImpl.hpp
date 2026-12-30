/**
 * @file SystemModelImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EMT system model.
 */

#pragma once
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/ComponentRegistry.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Utilities/Parallel.hpp>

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
    SystemModel<scalar_type, index_type>::SystemModel(const ModelDataT& data, Network network)
      : network_(network), monitor_(std::make_unique<MonitorT>(time_))
    {
      data.checkConnections();
      ComponentT::setSystemBase(data.freq_base, data.va_base);
      size_ = 0;
      addGroup(data);
      partition_begin_ = buses_.size();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::append(const ModelDataT& group)
    {
      if (this->allocated_ || network_ != Network::compact)
        throw std::logic_error("Append requires an unallocated compact system");
      if (group.freq_base != this->freq_system_base_ || group.va_base != this->va_system_base_)
        throw std::invalid_argument("Different system bases in reader group");
      addGroup(group);
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::releaseBuses(std::span<const IdxT> interface_buses)
    {
      retained_buses_.insert(interface_buses.begin(), interface_buses.end());
      if (this->allocated_ || network_ != Network::compact)
        throw std::logic_error("Cannot release buses of this system");
      size_t keep = partition_begin_;
      for (size_t i = keep; i < buses_.size(); ++i)
      {
        auto& bus = *buses_[i];
        if (retained_buses_.contains(bus.busID()) || (bus.getMonitor() && !bus.getMonitor()->empty()))
        {
          if (keep != i)
          {
            buses_[keep]       = std::move(buses_[i]);
            bus_offsets_[keep] = bus_offsets_[i];
          }
          ++keep;
          continue;
        }
        if (bus.allocate() != 0 || bus.initialize() != 0 || bus.setAbsoluteTolerance(ONE<RealT>) != 0)
          throw std::invalid_argument(std::format("Invalid initial voltage at bus {}", bus.busID()));
        for (IdxT j = 0; j < bus.size(); ++j)
          initial_.push_back({bus_offsets_[i] + j, bus.y().getData()[j], bus.yp().getData()[j], bus.absoluteTolerance().getData()[j]});
        buses_by_id_.erase(bus.busID());
      }
      buses_.resize(keep);
      bus_offsets_.resize(keep);
      partition_begin_ = keep;
      retained_buses_.clear();
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::addGroup(const ModelDataT& data)
    {

      for (const auto& busdata : data.bus)
      {
        auto bus = std::make_unique<Bus<ScalarT, IdxT>>(busdata);
        if (!buses_by_id_.emplace(busdata.bus_id, bus.get()).second)
          throw std::invalid_argument(std::format("Duplicate bus {}", busdata.bus_id));
        if (network_ == Network::compact)
        {
          if (!bus->verify().errors().empty())
            throw std::invalid_argument(std::format("Invalid bus {}", busdata.bus_id));
          bus->setIndexOffset(size_);
          bus_offsets_.push_back(size_);
          size_ += bus->size();
        }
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
        // A source may be in a later group. CaseReader checks the completed connections.
        const auto connect = [this](const auto& ports)
        {
          for (const auto& [name, id] : ports)
          {
            if (!signals_.find(id))
            {
              signals_.add({std::to_string(id), id});
            }
          }
        };
        connect(device.signal_inputs);
        connect(device.signal_outputs);
      }

      const auto& registry = ComponentRegistry<ScalarT, IdxT>::instance();
      const auto  find_bus = [this](IdxT id)
      { return getBus(id); };
      for (const auto& device : data.device)
      {
        const auto& entry     = registry.at(device.device_class);
        auto        component = entry.create(device, find_bus, signals_);
        const auto  label     = device.label();
        component->setSystemBase(this->freq_system_base_, this->va_system_base_);
        if (network_ == Network::compact && entry.storage == ComponentRegistry<ScalarT, IdxT>::Storage::network
            && device.monitored_variables.empty() && device.signal_inputs.empty() && device.signal_outputs.empty())
        {
          stamp(*component, label);
          size_ += component->size();
          continue;
        }
        if (network_ == Network::compact)
          for (const auto& [name, port] : device.buses)
            retained_buses_.insert(port.number);
        offsets_.push_back(size_);
        size_ += component->size();
        if (!devices_.emplace(label, component.get()).second)
        {
          throw std::invalid_argument(std::format("Duplicate device label '{}'", label));
        }
        if (component->hasHistory())
        {
          histories_.push_back(component.get());
        }
        component_labels_.push_back(label);
        components_.push_back(std::move(component));
      }
      if (network_ == Network::explicit_devices)
      {
        for (const auto& bus : buses_)
        {
          bus_offsets_.push_back(size_);
          size_ += bus->size();
        }
      }
    }

    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::~SystemModel() = default;

    /**
     * @brief Set the system bases for all devices.
     * @param[in] freq Base frequency in Hz.
     * @param[in] va Base apparent power in VA.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setSystemBase(RealT freq, RealT va)
    {
      if (network_ == Network::compact && (freq != this->freq_system_base_ || va != this->va_system_base_))
        throw std::logic_error("Cannot rescale an assembled network");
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
      if (initialized_)
        throw std::logic_error("Cannot reallocate a compact network");
      computeSize();
      if (const int status = ComponentT::allocate())
      {
        return status;
      }
      if (const int status = bindChildren())
      {
        return status;
      }
      if (!this->verifyAndLog())
      {
        throw std::runtime_error("SystemModel allocation failed");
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
      w_size_ = h_size_ = 0;
      for (const auto& component : components_)
      {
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
      size_t index    = 0;
      IdxT   w_offset = 0;
      IdxT   h_offset = 0;
      for (const auto& component : components_)
      {
        if (const int status = component->bind(*this, offsets_[index++], w_offset, h_offset))
        {
          return status;
        }
        w_offset += component->inputSize();
        h_offset += component->couplingSize();
      }
      index = 0;
      for (const auto& bus : buses_)
      {
        if (const int status = bus->bind(y_,
                                         yp_,
                                         f_,
                                         abs_tol_,
                                         y_indices_,
                                         f_indices_,
                                         bus_offsets_[index++]))
        {
          return status;
        }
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
          checks.fail(std::format("{}: {}", component_labels_[i], error));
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
     * @brief Initialize the buses, then the devices, and check that the state is consistent.
     *
     * @return 0 if successful, non-zero if the state is missing or inconsistent.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::initialize()
    {
      if (initialized_)
        throw std::logic_error("Cannot reinitialize a compact network");
      for (const auto& state : initial_)
      {
        y_.getData()[state.index]       = state.value;
        yp_.getData()[state.index]      = state.rate;
        abs_tol_.getData()[state.index] = tolerance_ * state.tolerance;
      }
      pending_openings_.clear();
      openings_.clear();
      updateTime(ZERO<RealT>, ZERO<RealT>);

      int status = [&]()
      {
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
            Log::error() << "Failed to initialize " << component_labels_[i] << '\n';
            return status;
          }
        }

        return 0;
      }();
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        status = exchange_->status(status);
#endif
      if (status)
        return status;
      y_.setDataUpdated();
      yp_.setDataUpdated();
      w_.setDataUpdated();

      status = checkInitialResidual();
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        status = exchange_->status(status);
#endif
      if (!status && network_ == Network::compact)
      {
        initialized_ = true;
        std::deque<State>().swap(initial_);
        std::deque<Stamp>().swap(stamps_);
      }
      return status;
    }

    /**
     * @brief Check that each residual is zero relative to the magnitudes of its terms.
     *
     * A sinusoid counts by its amplitude, so a residual whose terms cross zero
     * keeps its scale. An equation with only differential variables
     * and no derivative, such as a current balance of inductive currents,
     * also constrains their derivatives.
     *
     * @pre All buses and devices have initialized their own variables.
     * @return 0 on success, negative for inconsistent data, or a model error.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::checkInitialResidual()
    {
      int status = evaluateResidual();
      if (!status)
        status = evaluateCooJacobians(y_.getData(), yp_.getData());
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        status = exchange_->status(status);
#endif
      if (status)
        return status;
      if (const int tag_status = tagDifferentiable())
        return tag_status;

      const auto*        f     = f_.getData();
      const auto*        y     = y_.getData();
      const auto*        yp    = yp_.getData();
      const RealT        omega = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      std::vector<RealT> scale(size_);
      std::vector<RealT> rate(size_);
      std::vector<bool>  constrains_rate(size_, true);
      const auto         account = [&](IdxT row, IdxT column, RealT dfdy, RealT dfdyp)
      {
        scale[row] += std::abs(dfdy) * std::hypot(y[column], yp[column] / omega) + std::abs(dfdyp * yp[column]);
        rate[row]  += dfdy * yp[column];
        if (dfdyp != ZERO<RealT> || (dfdy != ZERO<RealT> && !tag_[column]))
        {
          constrains_rate[row] = false;
        }
      };
      for (const auto& stamp : stamps_)
      {
        account(stamp.row, stamp.column, stamp.value, stamp.rate);
      }
      for (const auto& component : components_)
      {
        const auto& coo = component->coo();
        for (IdxT i = 0; i < component->nnz(); ++i)
        {
          account(coo.rows[i], coo.columns[i], coo.dfdy[i], coo.dfdyp[i]);
        }
      }

#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        exchange_->initial(y, yp, f_.getData(), scale.data(), rate.data(), constrains_rate);
#endif
      const auto negligible = [](RealT value, RealT terms)
      {
        return std::isfinite(terms)
               && std::abs(value) <= INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, terms);
      };
      size_t component = 0;
      for (IdxT row = 0; row < size_; ++row)
      {
        const bool state = negligible(f[row], scale[row]);
        if (!state || (constrains_rate[row] && !negligible(rate[row] / omega, scale[row])))
        {
          while (component < components_.size() && offsets_[component] + components_[component]->size() <= row)
          {
            ++component;
          }
          std::string label  = "Network";
          IdxT        offset = 0;
          if (component < components_.size() && offsets_[component] <= row)
          {
            label  = component_labels_[component];
            offset = offsets_[component];
          }
          else
          {
            for (size_t i = 0; i < buses_.size(); ++i)
            {
              if (row >= bus_offsets_[i] && row - bus_offsets_[i] < buses_[i]->size())
              {
                label  = std::format("Bus_{}", buses_[i]->busID());
                offset = bus_offsets_[i];
                break;
              }
            }
          }
          Log::error() << label << ": inconsistent initial " << (state ? "derivatives" : "state")
                       << " in equation " << row + 1 - offset << ", residual " << (state ? rate[row] : f[row]) << '\n';
          return -1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* SystemModel<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /// Register each model once. Its getters follow the bound vectors.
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

    /// Configure output before allocation starts the monitors.
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::addMonitorSink(
        const Model::VariableMonitorBase::SinkSpec& spec)
    {
      if (this->allocated_)
      {
        Log::error() << "Monitor sinks must be added before allocate()\n";
        return -1;
      }
      monitor_->addSink(spec);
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
      if (initialized_)
        return 0;
      std::fill(tag_.begin(), tag_.end(), false);
      for (const auto& stamp : stamps_)
        if (stamp.rate != ZERO<RealT>)
          tag_[stamp.column] = true;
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

#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        exchange_->tags(tag_);
#endif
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
      if (initialized_)
      {
        for (IdxT i = 0; i < size_; ++i)
          abs_tol_.getData()[i] *= rel_tol / tolerance_;
      }
      for (const auto& state : initial_)
        abs_tol_.getData()[state.index] = rel_tol * state.tolerance;
      tolerance_ = rel_tol;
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
      gather(y_.getData(), yp_.getData());
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::gather(View y, View yp)
    {
      const auto* w_indices = w_indices_.getData();
      auto*       w         = w_.getData();
      Utilities::forEachBlock(w_size_,
                              [&](IdxT first, IdxT last)
                              {
                                for (IdxT j = first; j < last; ++j)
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
                              });
      w_.setDataUpdated();
    }

    /// Add the coupling terms to their residuals.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::scatter()
    {
      scatter(f_.getData());
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::scatter(View f)
    {
      if (!h_size_)
      {
        return;
      }
      const auto* h = h_.getData();
      Utilities::forEachBlock(size_,
                              [&](IdxT first, IdxT last)
                              {
                                for (IdxT row = first; row < last; ++row)
                                {
                                  for (const IdxT entry : coupling_[row])
                                  {
                                    f[row] += h[entry];
                                  }
                                }
                              });
    }

    /// Independent components have different costs. Return errors in component order.
    template <typename scalar_type, typename index_type>
    template <typename Visit>
    int SystemModel<scalar_type, index_type>::evaluateComponents(const Visit& visit)
    {
      constexpr size_t GRAIN = 32;
      if (components_.size() <= GRAIN || !Utilities::useThreads())
      {
        for (const auto& device : components_)
        {
          if (const int status = visit(*device))
          {
            return status;
          }
        }
        return 0;
      }
      status_.resize(components_.size());
      Utilities::parallelFor(components_.size(), GRAIN, [&](size_t i)
                             { status_[i] = visit(*components_[i]); });
      for (int status : status_)
      {
        if (status)
        {
          return status;
        }
      }
      return 0;
    }

    /// The component already owns a slice of the accepted state. Restore it even on failure.
    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::Trial::Trial(ComponentT& component, View values, View rates, View residual)
      : device(component), y(device.y().getData()), yp(device.yp().getData()), f(device.getResidual().getData())
    {
      if (device.size() == 0)
      {
        return;
      }
      const auto offset = device.getVariableIndex(0);
      device.y().setData(&values[offset], device.size());
      device.yp().setData(&rates[offset], device.size());
      if (residual.owned)
      {
        device.getResidual().setData(&residual[offset], device.size());
      }
    }

    template <typename scalar_type, typename index_type>
    SystemModel<scalar_type, index_type>::Trial::~Trial()
    {
      if (device.size() == 0)
      {
        return;
      }
      device.y().setData(y, device.size());
      device.yp().setData(yp, device.size());
      device.getResidual().setData(f, device.size());
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateResidual()
    {
      const int status = evaluateResidualAt(y_.getData(), yp_.getData(), f_.getData());
      f_.setDataUpdated();
      return status;
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateResidualAt(View y, View yp, View f, const std::function<void()>& wait)
    {
      if (linear_y_.empty())
      {
        Utilities::forEachBlock(size_, [&](IdxT first, IdxT last)
                                { for (IdxT row=first;row<last;++row) f[row]=ZERO<ScalarT>; });
        if (wait)
          wait();
      }
      else
        linearResidual(y, yp, f, wait);
      gather(y, yp);
      const int status = evaluateComponents(
          [&](ComponentT& device)
          {
            Trial trial(device, y, yp, f);
            return device.evaluateResidual();
          });
      if (status)
      {
        return status;
      }
      scatter(f);
      h_.setDataUpdated();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::updateTime(RealT t, RealT a)
    {
      ComponentT::updateTime(t, a);
      Utilities::forEachBlock(components_.size(),
                              [&](size_t first, size_t last)
                              {
                                for (size_t i = first; i < last; ++i)
                                {
                                  components_[i]->updateTime(t, a);
                                }
                              });
    }

    /// Whether a component records the accepted steps
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::hasHistory() const
    {
      return !histories_.empty();
    }

    /// Apply a solver tolerance override only to components that keep history.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setHistoryTolerance(RealT rel_tol, RealT abs_tol)
    {
      for (auto* component : histories_)
      {
        component->setHistoryTolerance(rel_tol, abs_tol);
      }
    }

    /// Record the accepted step at every component with history.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::acceptStep(RealT t, bool restart)
    {
      for (auto* component : histories_)
      {
        component->acceptStep(t, restart);
      }
    }

    /// Next arrival at any component
    template <typename scalar_type, typename index_type>
    typename SystemModel<scalar_type, index_type>::RealT SystemModel<scalar_type, index_type>::nextArrival() const
    {
      RealT t = std::numeric_limits<RealT>::infinity();
      for (const auto* component : histories_)
      {
        t = std::min(t, component->nextArrival());
      }
      return t;
    }

    /// Apply the arrivals at every component, and return whether a value jumps.
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::applyArrival(RealT t)
    {
      bool jump = false;
      for (auto* component : histories_)
      {
        jump = component->applyArrival(t) || jump;
      }
      return jump;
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

    /// Set one open input and report whether its value jumps.
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::set(const std::string& label, const std::string& input, const std::vector<RealT>& values)
    {
      const InputChange change{label, input, values};
      return set(std::span(&change, 1));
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
        IdxT                          input;
        RealT                         value;
        std::optional<PendingOpening> opening;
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
          std::optional<PendingOpening> opening;
          if (block->opening_current)
          {
            if (value != ZERO<RealT> && value != ONE<RealT>)
            {
              throw std::invalid_argument(std::format("{}: '{}' takes 0 or 1", label, input));
            }
            if (value == ONE<RealT>)
            {
              opening = PendingOpening{device->getVariableIndex(*block->opening_current + phase), label, phase + 1};
            }
          }
          entries.push_back({block->offset + phase, value, std::move(opening)});
        }
      }

      bool  jump = false;
      auto* w    = w_.getData();
      for (auto& [input, value, opening] : entries)
      {
        if (opening && w[input] == ZERO<RealT>)
        {
          if (y_.getData()[opening->current] != ZERO<RealT>)
          {
            pending_openings_.insert_or_assign(input, std::move(*opening));
            continue;
          }
          openPhase(input, *opening);
        }
        else if (w[input] != value)
        {
          w[input] = value;
          jump     = true;
        }
        pending_openings_.erase(input);
      }
      w_.setDataUpdated();
      return jump;
    }

    /// Immediate and root-triggered openings have the same observable effect.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::openPhase(IdxT input, PendingOpening& opening)
    {
      w_.getData()[input] = ONE<RealT>;
      openings_.push_back({std::move(opening.label), opening.phase, time_});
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
      return evaluateRootsAt(y, roots);
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateRootsAt(Model::TrialVector<const ScalarT> y, ScalarT* roots)
    {
      for (const auto& [input, pending] : pending_openings_)
      {
        *roots++ = y[pending.current];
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
          openPhase(it->first, it->second);
          it = pending_openings_.erase(it);
        }
        else
        {
          ++it;
        }
      }
      w_.setDataUpdated();
    }

    /// Return pointer to a device by label (device class and case-file ID, e.g. "LoadZ_LD1")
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
