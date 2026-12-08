#include "SteadyState.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>

namespace GridKit::PhasorDynamics
{
  SteadyState::SteadyState(const DataT& data)
    : data_(data)
  {
    if (!(data.va_base > 0.0 && data.freq_base > 0.0))
    {
      throw std::invalid_argument("System power and frequency bases must be positive");
    }
    assemble(data, {});
    for (const auto& [number, bus] : buses_)
    {
      for (IdxT axis = 0; axis < 2; ++axis)
      {
        std::vector<IdxT> currents;
        for (const auto& terminal : bus.currents)
        {
          currents.push_back(terminal[axis]);
        }
        addEquation(std::format("Bus {}: sum of {}", number, axis == 0 ? "ir" : "ii"), currents, [currents](Values x)
                    {
                      RealT sum = 0;
                      for (auto i : currents)
                      {
                        sum += x[i];
                      }
                      return sum; });
      }
    }
  }

  void SteadyState::assemble(const DataT& data, std::set<IdxT> visible)
  {
    if (data.freq_base != data_.freq_base || data.va_base != data_.va_base)
    {
      throw std::invalid_argument("Subsystem bases must match the system bases");
    }
    using Type = DataT::BusDataT::BusType;
    for (const auto& entry : data.bus)
    {
      const auto number = entry.bus_id;
      const auto label  = std::format("Bus {}", number);
      if (entry.bus_type != Type::DEFAULT && entry.bus_type != Type::SLACK)
      {
        throw std::invalid_argument(label + ": unsupported steady-state bus type");
      }
      const Model::InitialValueReader state(entry, "Bus");
      const auto                      vr = variable(label + ".Vr", state.readReal(BusInitialValues::Vr).value_or(1.0));
      const auto                      vi = variable(label + ".Vi", state.readReal(BusInitialValues::Vi).value_or(0.0));
      Bus                             bus{vr, vi, entry.bus_type == Type::SLACK, {}, {}};
      if (bus.slack)
      {
        bus.currents.push_back({variable(label + ".ir", 0.0), variable(label + ".ii", 0.0)});
      }
      if (!buses_.emplace(number, std::move(bus)).second)
      {
        throw std::invalid_argument(label + ": duplicate bus number");
      }
      visible.insert(number);
    }

    struct Signal
    {
      std::optional<IdxT> index;
      std::string         producer;
    };

    std::map<IdxT, Signal> signals;
    for (const auto& signal : data.signal)
    {
      if (!signals.try_emplace(signal.signal_id).second)
      {
        throw std::invalid_argument(std::format("Duplicate signal {} in {}", signal.signal_id, data.id));
      }
    }
    std::map<IdxT, RealT> output_guesses;
    auto                  lookup = [&](IdxT id) -> std::optional<IdxT>
    {
      if (!visible.contains(id))
      {
        throw std::invalid_argument(std::format("Unknown bus {} in {}", id, data.id));
      }
      return id;
    };
    auto addDevice = [&]<typename Data, size_t N>(auto, const Data& device, const std::array<std::optional<IdxT>, N>& buses)
    {
      const auto& id = device.disambiguation_string;
      if (!data.subsystems.empty())
      {
        throw std::invalid_argument("A system with subsystems cannot contain devices");
      }
      if (id.empty() || !fields_.try_emplace(id).second)
      {
        throw std::invalid_argument("Missing or duplicate case device id: " + id);
      }
      auto& fields = fields_.at(id);
      auto  bind   = [&](auto port, IdxT number, bool output)
      {
        const auto it = signals.find(number);
        if (it == signals.end())
        {
          throw std::invalid_argument(std::format("{}: unknown signal {}", id, number));
        }
        auto&             signal = it->second;
        const std::string name(Utilities::enum_name(port));
        if (!signal.index)
        {
          signal.index = variable(std::format("signal {} ({}.{})", number, id, name), 0.0);
        }
        if (output)
        {
          if (!signal.producer.empty())
          {
            throw std::invalid_argument(std::format("Signal {} driven by both {} and {}", number, signal.producer, id));
          }
          signal.producer = id;
        }
        fields.emplace(name, *signal.index);
      };
      visitSignalConnections(device, [&](auto key, auto number)
                             { bind(key, number, false); },
                             [&](auto key, auto number)
                             { bind(key, number, true); });

      auto openPort = [&](auto port)
      {
        const std::string name(Utilities::enum_name(port));
        if (!fields.contains(name))
        {
          fields.emplace(name, variable(id + "." + name, 0.0));
        }
      };
      for (auto key : Utilities::enum_values<typename Data::SignalInputs>())
      {
        openPort(key);
      }
      for (auto key : Utilities::enum_values<typename Data::SignalOutputs>())
      {
        openPort(key);
      }

      if constexpr (requires { addSteadyState(*this, device, buses); })
      {
        addSteadyState(*this, device, buses);
      }
      else
      {
        throw std::invalid_argument(device.label() + ": no steady-state equations");
      }

      const Model::InitialValueReader state(device, "SteadyState");
      for (auto key : Utilities::enum_values<typename Data::InitialValues>())
      {
        if (auto it = fields.find(Utilities::enum_name(key)); it != fields.end())
        {
          if (auto value = state.readReal(key))
          {
            guesses_[it->second] = *value;
            if (Utilities::enum_cast<typename Data::SignalOutputs>(Utilities::enum_name(key)))
            {
              output_guesses[it->second] = *value;
            }
          }
        }
      }
    };
    visitConnectedDevices<RealT>(data, lookup, addDevice);
    for (const auto& [index, value] : output_guesses)
    {
      guesses_[index] = value;
    }
    for (const auto& [number, signal] : signals)
    {
      if (signal.index && signal.producer.empty())
      {
        throw std::invalid_argument(std::format("Signal {} in {} has no producer", number, data.id));
      }
    }
    for (const auto& child : data.subsystems)
    {
      assemble(child, visible);
    }
  }

  SteadyState::IdxT SteadyState::variable(const std::string& name, RealT guess)
  {
    names_.push_back(name);
    guesses_.push_back(guess);
    fixed_.emplace_back();
    return names_.size() - 1;
  }

  SteadyState::IdxT SteadyState::bus(IdxT number, BusInitialValues key) const
  {
    const auto& bus = buses_.at(number);
    return key == BusInitialValues::Vr ? bus.vr : bus.vi;
  }

  SteadyState::IdxT SteadyState::field(const std::string& device, std::string_view name) const
  {
    const auto it = fields_.find(device);
    if (it == fields_.end() || !it->second.contains(name))
    {
      throw std::invalid_argument(std::format("Unknown steady-state field {}.{}", device, name));
    }
    return it->second.find(name)->second;
  }

  SteadyState::Terminal SteadyState::terminal(IdxT number, const std::string& device, std::string_view ir, std::string_view ii)
  {
    auto& bus     = buses_.at(number);
    auto  current = [&](std::string name)
    {
      const auto index = variable(device + "." + name, 0.0);
      if (!fields_.at(device).emplace(name, index).second)
      {
        throw std::invalid_argument(device + ": duplicate terminal field " + name);
      }
      return index;
    };
    std::array pair{current(std::string(ir)), current(std::string(ii))};
    bus.currents.push_back(pair);
    return {bus.vr, bus.vi, pair[0], pair[1]};
  }

  void SteadyState::connectBuses(IdxT first, IdxT second)
  {
    buses_.at(first).neighbors.push_back(second);
    buses_.at(second).neighbors.push_back(first);
  }

  void SteadyState::setPowerTerminal(const std::string& device, Terminal terminal)
  {
    power_terminals_.emplace(device, terminal);
  }

  void SteadyState::fix(IdxT variable, RealT value)
  {
    auto& fixed = fixed_.at(variable);
    if (!std::isfinite(value) || (fixed && *fixed != value))
    {
      throw std::invalid_argument("Invalid or conflicting specification for " + names_[variable]);
    }
    fixed = value;
  }

  void SteadyState::addEquation(std::string name, std::vector<IdxT> variables, std::function<RealT(Values)> evaluate)
  {
    for (IdxT i : variables)
    {
      if (i >= names_.size())
      {
        throw std::out_of_range("Unknown variable in " + name);
      }
    }
    if (!equation_names_.insert(name).second)
    {
      throw std::invalid_argument("Duplicate steady-state equation: " + name);
    }
    equations_.push_back({std::move(name), std::move(variables), std::move(evaluate)});
  }

  void SteadyState::check(std::string name, std::function<bool(Values)> valid)
  {
    checks_.emplace_back(std::move(name), std::move(valid));
  }

  void SteadyState::voltageMagnitude(IdxT number, RealT magnitude)
  {
    if (!(magnitude > 0 && std::isfinite(magnitude)))
    {
      throw std::invalid_argument("Voltage magnitude must be finite and positive");
    }
    const auto& b = buses_.at(number);
    equation(std::format("Bus {}.Vm", number), [=](double vr, double vi)
             { return vr * vr + vi * vi - magnitude * magnitude; },
             b.vr,
             b.vi);
  }

  void SteadyState::voltageAngle(IdxT number, RealT radians)
  {
    const auto& b = buses_.at(number);
    const auto  c = std::cos(radians), s = std::sin(radians);
    equation(std::format("Bus {} voltage angle", number), [=](double vr, double vi)
             { return vi * c - vr * s; },
             b.vr,
             b.vi);
    check(std::format("Bus {} voltage angle is on the opposite branch", number),
          [vr = b.vr, vi = b.vi, c, s](Values x)
          { return x[vr] * c + x[vi] * s > 0; });
    angle_references_.insert(number);
  }

  void SteadyState::activePower(const std::string& device, RealT p)
  {
    const auto t = power_terminals_.at(device);
    equation(device + ".p", [=](double vr, double vi, double ir, double ii)
             { return vr * ir + vi * ii - p; },
             t.vr,
             t.vi,
             t.ir,
             t.ii);
  }

  void SteadyState::reactivePower(const std::string& device, RealT q)
  {
    const auto t = power_terminals_.at(device);
    equation(device + ".q", [=](double vr, double vi, double ir, double ii)
             { return vi * ir - vr * ii - q; },
             t.vr,
             t.vi,
             t.ir,
             t.ii);
  }

  void SteadyState::shareReactivePower(const std::string& first, const std::string& second, RealT fraction)
  {
    const auto a = power_terminals_.at(first), b = power_terminals_.at(second);
    if (a.vr != b.vr || first == second || !(fraction >= 0 && fraction <= 1))
    {
      throw std::invalid_argument("Reactive sharing requires two machines at the same bus and a fraction in [0,1]");
    }
    equation(first + "/" + second + ".q", [=](double vr, double vi, double ar, double ai, double br, double bi)
             { return (1 - fraction) * (vi * ar - vr * ai) - fraction * (vi * br - vr * bi); },
             a.vr,
             a.vi,
             a.ir,
             a.ii,
             b.ir,
             b.ii);
  }

  void SteadyState::writeValues(DataT& data, Values x) const
  {
    for (auto& entry : data.bus)
    {
      const auto& b                              = buses_.at(entry.bus_id);
      entry.initial_values[BusInitialValues::Vr] = x[b.vr];
      entry.initial_values[BusInitialValues::Vi] = x[b.vi];
    }
    visitDeviceData([&](const auto& manifest, auto& devices)
                    {
      for (auto& device : devices)
      {
        const auto& fields = fields_.at(device.disambiguation_string);
        for (const auto& entry : manifest.initial_values)
        {
          if (auto it = fields.find(entry.name()); it != fields.end())
          {
            device.initial_values[entry.key] = x[it->second];
          }
        }
      } },
                    data);
    for (auto& child : data.subsystems)
    {
      writeValues(child, x);
    }
  }
} // namespace GridKit::PhasorDynamics
