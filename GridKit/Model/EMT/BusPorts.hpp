/**
 * @file BusPorts.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Buses connected to an EMT component.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <format>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/BusBase.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// A terminal with a fixed, ordered selection of distinct bus phases.
    template <typename scalar_type, typename index_type>
    class BusPort
    {
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using BusT    = BusBase<ScalarT, IdxT>;

      using RealT = typename Model::Evaluator<ScalarT, IdxT>::RealT;

    public:
      /**
       * @brief Select distinct bus phases in terminal order.
       * @param[in] bus Bus supplying voltages and current balance rows.
       * @param[in] phases One-based phase numbers. Empty selects the whole bus.
       * @throws std::invalid_argument for repeated or absent phases.
       */
      void connect(const BusT* bus, std::span<const IdxT> phases = {})
      {
        assert(bus != nullptr);
        for (auto it = phases.begin(); it != phases.end(); ++it)
        {
          if (*it == 0 || *it > bus->numPhases()
              || std::find(phases.begin(), it, *it) != it)
          {
            throw std::invalid_argument(
                std::format("Bus {}: invalid or repeated phase {}", bus->busID(), *it));
          }
        }
        bus_ = bus;
        phases_.assign(phases.begin(), phases.end());
      }

      bool connected() const noexcept
      {
        return bus_ != nullptr;
      }

      /**
       * @brief Width of a terminal or a device block using local phases.
       * @param[in] phases One-based local phases, possibly repeated.
       * @return Zero for a missing bus or an invalid local phase.
       */
      IdxT size(std::span<const IdxT> phases = {}) const
      {
        if (!connected())
        {
          return 0;
        }
        const IdxT width = phases_.empty() ? bus_->numPhases()
                                           : static_cast<IdxT>(phases_.size());
        for (const IdxT phase : phases)
        {
          if (phase == 0 || phase > width)
          {
            return 0;
          }
        }
        return phases.empty() ? width : static_cast<IdxT>(phases.size());
      }

      /// Map a validated local phase block to the voltage columns.
      void setVoltageIndices(IdxT* indices, std::span<const IdxT> phases = {}) const
      {
        select([this](IdxT i)
               { return bus_->getVariableIndex(i); },
               indices,
               phases);
      }

      /// Map a validated local phase block to the current balance rows.
      void setResidualIndices(IdxT* indices, std::span<const IdxT> phases = {}) const
      {
        select([this](IdxT i)
               { return bus_->getResidualIndex(i); },
               indices,
               phases);
      }

      /// Live voltage for a monitor, indexed from zero in terminal order.
      ScalarT voltage(IdxT phase) const
      {
        return bus_->y().getData()[busPhase(phase)];
      }

      /// Live voltage derivative for a monitor, indexed from zero.
      ScalarT voltageDerivative(IdxT phase) const
      {
        return bus_->yp().getData()[busPhase(phase)];
      }

      /// Voltage base of the connected bus in V.
      RealT baseVoltage() const
      {
        return bus_->baseVoltage();
      }

      /// Select saved voltages independently of the initialization order.
      InitialValue<RealT> initialVoltage(std::span<const IdxT> phases = {}) const
      {
        const auto& v = bus_->initialVoltage();
        if (v.values.empty() || (phases_.empty() && phases.empty()))
        {
          return v;
        }
        InitialValue<RealT> result{v.omega, {}};
        result.values.resize(size(phases));
        select([&v](IdxT i)
               { return v.values[i]; },
               result.values.data(),
               phases);
        return result;
      }

    private:
      /// Convert a zero-based terminal index to a zero-based bus index.
      IdxT busPhase(IdxT phase) const
      {
        assert(phase < size());
        return phases_.empty() ? phase : phases_[phase] - 1;
      }

      /// Compose the device's local phase map with the terminal selection.
      template <typename Source, typename value_type>
      void select(Source source, value_type* target, std::span<const IdxT> phases) const
      {
        const IdxT count = size(phases);
        for (IdxT i = 0; i < count; ++i)
        {
          target[i] = source(busPhase(phases.empty() ? i : phases[i] - 1));
        }
      }

      const BusT*       bus_{nullptr};
      std::vector<IdxT> phases_;
    };

    /// Set of buses connected to a component.
    template <typename scalar_type, typename index_type, typename model_data_type>
    class BusPorts : public Utilities::EnumMap<typename model_data_type::Buses,
                                               BusPort<scalar_type, index_type>>
    {
      using ScalarT    = scalar_type;
      using ModelDataT = model_data_type;
      using IdxT       = index_type;
      using BusEnumT   = ModelDataT::Buses;
      using BusT       = BusBase<ScalarT, IdxT>;

    public:
      template <typename find_type>
        requires std::is_invocable_r_v<BusT*, find_type, IdxT>
      void connect(const ModelDataT& data, find_type&& find)
      {
        for (const auto& [bus, port] : data.buses)
        {
          (*this)[bus].connect(find(port.number), port.phases);
        }
      }

      /**
       * @brief Verify each required terminal against the model dimensions.
       * @param[in,out] checks Accumulates missing or mismatched terminals.
       * @param[in] num_phases Expected widths in bus port enum order.
       */
      void verify(
          Model::ConfigurationChecks&                               checks,
          const std::array<IdxT, Utilities::enum_size<BusEnumT>()>& num_phases) const
      {
        for (auto key : Utilities::enum_values<BusEnumT>())
        {
          const auto& port     = (*this)[key];
          const IdxT  expected = num_phases[static_cast<size_t>(key)];
          if (!port.connected())
          {
            checks.fail(std::format("bus port '{}' is required", Utilities::enum_name(key)));
          }
          else if (port.size() != expected)
          {
            checks.fail(std::format("bus port '{}' connects {} phases, expected {}",
                                    Utilities::enum_name(key),
                                    port.size(),
                                    expected));
          }
        }
      }
    };
  } // namespace EMT
} // namespace GridKit
