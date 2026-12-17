#include <cmath>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>

#include "ComponentState.hpp"

namespace GridKit::PhasorDynamics
{
  using BusType = SteadyState::DataT::BusDataT::BusType;

  size_t steady::System::variable(std::string name, double guess)
  {
    variables.push_back({std::move(name), guess, {}, {}});
    return variables.size() - 1;
  }

  void steady::System::fix(size_t index, double value)
  {
    auto& v = variables.at(index);
    if (!std::isfinite(value) || (v.fixed && *v.fixed != value))
      throw std::invalid_argument("Invalid or conflicting specification for " + v.name);
    v.fixed = value;
  }

  void steady::System::connect(size_t first, size_t second)
  {
    buses.at(first).neighbors.push_back(second);
    buses.at(second).neighbors.push_back(first);
  }

  struct SteadyState::Impl
  {
    DataT                    data;
    steady::System           system;
    std::set<std::string>    targets;
    std::map<size_t, double> guesses;

    const steady::Bus& terminal(const std::string& id) const
    {
      if (!system.terminals.contains(id))
        throw std::invalid_argument("Expected an active single-terminal injection: " + id);
      return system.buses.at(system.terminals.at(id));
    }

    void bind(DataT& scope, std::set<size_t> visible);
    void write(DataT& scope, const std::vector<double>& values) const;
    void validate(const DataT& solved, const std::vector<double>& values) const;

    template <class Function, class... Indices>
    void target(std::string name, double value, Function fn, Indices... indices)
    {
      if (!std::isfinite(value) || !targets.insert(name).second)
        throw std::invalid_argument("Invalid or duplicate target " + name);
      system.equations.push_back(steady::equation(std::move(name), fn, indices...));
    }
  };

  SteadyState::SteadyState(const DataT& data)
    : impl_(std::make_unique<Impl>())
  {
    if (!(std::isfinite(data.va_base) && data.va_base > 0 && std::isfinite(data.freq_base) && data.freq_base > 0))
      throw std::invalid_argument("System power and frequency bases must be finite and positive");
    impl_->data = data;
    impl_->bind(impl_->data, {});
  }

  SteadyState::~SteadyState() = default;

  size_t SteadyState::bus(size_t number, BusInitialValues key) const
  {
    if (!impl_->system.buses.contains(number))
      throw std::invalid_argument(std::format("Unknown bus {}", number));
    const auto& b = impl_->system.buses.at(number);
    return key == BusInitialValues::Vr ? b.vr : b.vi;
  }

  size_t SteadyState::field(const std::string& device, std::string_view name) const
  {
    const auto& fields = impl_->system.fields;
    const auto  it     = fields.find(device);
    if (it == fields.end() || !it->second.contains(name))
      throw std::invalid_argument(std::format("Unknown steady-state field {}.{}", device, name));
    return it->second.find(name)->second;
  }

  void SteadyState::fix(size_t variable, double value)
  {
    impl_->system.fix(variable, value);
  }

  void SteadyState::free(size_t variable)
  {
    auto&       system = impl_->system;
    const auto& v      = system.variables.at(variable);
    if (!system.free_inputs.insert(variable).second)
      throw std::invalid_argument("Duplicate free input: " + v.name);
  }

  void SteadyState::guess(size_t variable, double value)
  {
    if (!std::isfinite(value))
      throw std::invalid_argument("Initial guess must be finite");
    if (variable >= impl_->system.variables.size())
      throw std::out_of_range("Unknown steady-state variable");
    impl_->guesses[variable] = value;
  }

  void SteadyState::voltageMagnitude(size_t number, double magnitude)
  {
    if (!(magnitude > 0))
      throw std::invalid_argument("Voltage magnitude must be positive");
    const auto& b = impl_->system.buses.at(number);
    impl_->target(std::format("Bus {}.Vm", number), magnitude, [magnitude](double vr, double vi)
                  { return vr * vr + vi * vi - magnitude * magnitude; },
                  b.vr,
                  b.vi);
  }

  void SteadyState::voltageAngle(size_t number, double radians)
  {
    const auto& b = impl_->system.buses.at(number);
    impl_->target(std::format("Bus {}.angle", number), radians, [c = std::cos(radians), s = std::sin(radians)](double vr, double vi)
                  { return vi * c - vr * s; },
                  b.vr,
                  b.vi);
    impl_->system.angles.emplace(number, radians);
    if (b.type != BusType::SLACK)
    {
      impl_->system.variables[b.vr].guess = std::cos(radians);
      impl_->system.variables[b.vi].guess = std::sin(radians);
    }
  }

  void SteadyState::activePower(const std::string& id, double p)
  {
    const auto& b = impl_->terminal(id);
    impl_->target(id + ".p", p, [p](double vr, double vi, double ir, double ii)
                  { return vr * ir + vi * ii - p; },
                  b.vr,
                  b.vi,
                  field(id, "ir"),
                  field(id, "ii"));
    impl_->system.active_power.emplace(id, p);
  }

  void SteadyState::reactivePower(const std::string& id, double q)
  {
    const auto& b = impl_->terminal(id);
    impl_->target(id + ".q", q, [q](double vr, double vi, double ir, double ii)
                  { return vi * ir - vr * ii - q; },
                  b.vr,
                  b.vi,
                  field(id, "ir"),
                  field(id, "ii"));
  }

  void SteadyState::Impl::bind(DataT& scope, std::set<size_t> visible)
  {
    if (scope.va_base != data.va_base || scope.freq_base != data.freq_base)
      throw std::invalid_argument("Subsystem bases must match the system bases");

    // A signal ID is meaningful only in its declaring subsystem.
    struct Signal
    {
      std::optional<size_t> index;
      std::string           producer;
    };

    std::map<size_t, Signal> signals;
    for (const auto& signal : scope.signal)
      if (!signals.try_emplace(signal.signal_id).second)
        throw std::invalid_argument(std::format("Duplicate signal {} in {}", signal.signal_id, scope.id));

    auto port = [&](size_t id, const std::string& name, bool output)
    {
      if (!signals.contains(id))
        throw std::invalid_argument(std::format("{} uses undeclared signal {}", name, id));
      auto& signal = signals.at(id);
      if (!signal.index)
        signal.index = system.variable(name);
      if (output)
      {
        if (!signal.producer.empty())
          throw std::invalid_argument("Signal driven by both " + signal.producer + " and " + name);
        signal.producer = name;
      }
      return *signal.index;
    };

    auto seed = [&](size_t index, std::optional<double> value, bool output)
    {
      if (!value)
        return;
      auto& variable = system.variables.at(index);
      if (variable.seed && std::abs(*variable.seed - *value) > INITIAL_STATE_TOLERANCE<double>)
        throw std::invalid_argument("Inconsistent starting values for " + variable.name);
      if (output || !variable.seed)
        variable.seed = value;
    };

    std::map<size_t, size_t> voltage_sources;
    for (const auto& b : scope.bus)
    {
      const auto number = b.bus_id;
      const auto label  = std::format("Bus {}", number);
      if (!visible.insert(number).second || system.buses.contains(number))
        throw std::invalid_argument(label + ": duplicate bus number");

      const Model::InitialValueReader state(b, "Bus");
      const bool                      receive  = b.bus_type == BusType::SIGNAL_VOLTAGE_IN;
      const bool                      send     = b.bus_type == BusType::SIGNAL_VOLTAGE_OUT;
      auto                            terminal = [&](auto key, bool output)
      {
        const auto name = label + "." + std::string(Utilities::enum_name(key));
        if constexpr (std::is_same_v<decltype(key), BusSignalInputs>)
        {
          if (!b.signal_inputs.contains(key))
            throw std::invalid_argument("Missing interface signal " + name);
          return port(b.signal_inputs.at(key), name, output);
        }
        else
          return port(b.signal_outputs.at(key), name, output);
      };
      steady::Bus           bus{0, 0, b.bus_type, {}, {}, {}};
      std::array<size_t, 2> current{};
      for (size_t axis = 0; axis < 2; ++axis)
      {
        const auto key         = axis ? BusInitialValues::Vi : BusInitialValues::Vr;
        const auto voltage_out = axis ? BusSignalOutputs::vi : BusSignalOutputs::vr;
        const auto current_out = axis ? BusSignalOutputs::ii : BusSignalOutputs::ir;
        auto&      voltage     = axis ? bus.vi : bus.vr;
        if (receive)
        {
          voltage = terminal(axis ? BusSignalInputs::vi : BusSignalInputs::vr, false);
          if (b.signal_outputs.contains(current_out))
            bus.outputs[axis] = terminal(current_out, true);
        }
        else if (send && b.signal_outputs.contains(voltage_out))
        {
          voltage = terminal(voltage_out, true);
          voltage_sources.emplace(voltage, number);
        }
        else
          voltage = system.variable(label + (axis ? ".Vi" : ".Vr"));
        system.variables[voltage].guess = axis ? 0.0 : 1.0;
        seed(voltage, state.readReal(key), !receive);
        if (send)
          current[axis] = terminal(axis ? BusSignalInputs::ii : BusSignalInputs::ir, false);
      }
      if (send)
        bus.currents.push_back(current);
      system.buses.emplace(number, std::move(bus));
    }
    for (const auto& b : scope.bus)
    {
      if (b.bus_type != BusType::SIGNAL_VOLTAGE_IN)
        continue;
      const auto& bus = system.buses.at(b.bus_id);
      if (voltage_sources.contains(bus.vr) || voltage_sources.contains(bus.vi))
      {
        if (!voltage_sources.contains(bus.vr) || !voltage_sources.contains(bus.vi)
            || voltage_sources.at(bus.vr) != voltage_sources.at(bus.vi))
          throw std::invalid_argument("Inconsistent interface voltage sources");
        system.connect(b.bus_id, voltage_sources.at(bus.vr));
      }
    }

    auto bindDevice = [&](auto& entry)
    {
      using Data     = std::decay_t<decltype(entry)>;
      using V        = typename Data::InitialValues;
      const auto& id = entry.disambiguation_string;
      if (id.empty() || !system.fields.try_emplace(id).second)
        throw std::invalid_argument("Missing or duplicate device id: " + id);
      if (!entry.active())
        return;
      for (auto key : Utilities::enum_values<typename Data::Buses>())
        if (!entry.buses.contains(key) || !visible.contains(entry.buses.at(key)))
          throw std::invalid_argument(id + ": missing terminal bus");
      if constexpr (requires { V::in_service; V::ir; V::ii; })
        system.terminals.emplace(id, entry.buses.at(Data::Buses::bus));

      auto&                           fields = system.fields.at(id);
      const Model::InitialValueReader reader(entry, id.c_str());
      for (auto key : Utilities::enum_values<V>())
      {
        const auto name = Utilities::enum_name(key);
        if (name == "in_service")
          continue;
        const auto input  = Utilities::enum_cast<typename Data::SignalInputs>(name);
        const auto output = Utilities::enum_cast<typename Data::SignalOutputs>(name);
        const auto label  = std::format("{}.{}", id, name);
        size_t     index;
        if (input && entry.signal_inputs.contains(*input))
          index = port(entry.signal_inputs.at(*input), label, false);
        else if (output && entry.signal_outputs.contains(*output))
          index = port(entry.signal_outputs.at(*output), label, true);
        else
          index = system.variable(label);
        fields.emplace(name, index);
        seed(index, reader.readReal(key), output.has_value());
      }

      // Keep guesses in the boundary vector. Only the branch status affects
      // the device equations before a complete dynamic state is available.
      if constexpr (std::is_same_v<Data, DataT::BranchDataT>)
        std::erase_if(entry.initial_values, [](const auto& field)
                      { return field.first != V::in_service; });
      else
        entry.initial_values.clear();
    };
    forEachDevice(scope, bindDevice);
    for (const auto& [id, signal] : signals)
      if (signal.index && signal.producer.empty())
        throw std::invalid_argument(std::format("Signal {} in {} has no producer", id, scope.id));
    for (auto& child : scope.subsystems)
      bind(child, visible);
  }

  void SteadyState::Impl::write(DataT& scope, const std::vector<double>& values) const
  {
    for (auto& entry : scope.bus)
    {
      const auto& bus                            = system.buses.at(entry.bus_id);
      entry.initial_values[BusInitialValues::Vr] = values[bus.vr];
      entry.initial_values[BusInitialValues::Vi] = values[bus.vi];
    }
    auto writeDevice = [&](auto& entry)
    {
      using V = typename std::decay_t<decltype(entry)>::InitialValues;
      if (!entry.active())
        return;
      if constexpr (requires { V::in_service; })
        entry.initial_values.try_emplace(V::in_service, true);
      const auto& fields = system.fields.at(entry.disambiguation_string);
      for (auto key : Utilities::enum_values<V>())
      {
        const auto name = Utilities::enum_name(key);
        if (name != "in_service")
          entry.initial_values[key] = values[fields.at(std::string(name))];
      }
    };
    forEachDevice(scope, writeDevice);
    for (auto& child : scope.subsystems)
      write(child, values);
  }

  void SteadyState::Impl::validate(const DataT& solved, const std::vector<double>& values) const
  {
    auto copy = data;
    applyState(makeState(solved), copy);
    auto disableOutput = [](auto& self, DataT& scope) -> void
    {
      scope.monitor_sink.clear();
      for (auto& child : scope.subsystems)
        self(self, child);
    };
    disableOutput(disableOutput, copy);

    SystemModel<double, size_t> model(copy);
    if (model.allocate() || model.initialize() || model.evaluateResidual())
      throw std::runtime_error("Solved operating point failed dynamic initialization");
    const auto* yp = model.yp().getData();
    const auto* f  = model.getResidual().getData();
    for (size_t i = 0; i < model.size(); ++i)
    {
      if (yp[i] != 0.0 || !(std::abs(f[i]) <= INITIAL_STATE_TOLERANCE<double>) )
        throw std::runtime_error(std::format("Invalid dynamic equilibrium at row {}, yp={}, F={}", i, yp[i], f[i]));
    }

    auto check = [&](size_t index, double value)
    {
      if (!(std::abs(values[index] - value) <= INITIAL_STATE_TOLERANCE<double>) )
        throw std::runtime_error("Dynamic boundary mismatch at " + system.variables[index].name);
    };
    auto checkScope = [&](auto& self, const DataT& scope, SystemModel<double, size_t>& runtime) -> void
    {
      for (const auto& b : scope.bus)
      {
        const auto& boundary = system.buses.at(b.bus_id);
        const auto* bus      = runtime.getBus(b.bus_id);
        check(boundary.vr, bus->Vr());
        check(boundary.vi, bus->Vi());
        if (boundary.outputs[0])
          check(*boundary.outputs[0], bus->Ir());
        if (boundary.outputs[1])
          check(*boundary.outputs[1], bus->Ii());
      }
      auto checkDevice = [&](const auto& entry)
      {
        if (!entry.active())
          return;
        const auto& fields = system.fields.at(entry.disambiguation_string);
        for (const auto& [port, id] : entry.signal_outputs)
        {
          const auto* signal = runtime.getSignalNode(id);
          if (!signal || !signal->linked())
            throw std::runtime_error(std::format("Unlinked dynamic signal {}", id));
          check(fields.at(std::string(Utilities::enum_name(port))), signal->read());
        }
      };
      forEachDevice(scope, checkDevice);
      for (size_t i = 0; i < scope.subsystems.size(); ++i)
        self(self, scope.subsystems[i], *runtime.getSubsystem(i));
    };
    checkScope(checkScope, solved, model);
  }

  SteadyState::Solution SteadyState::solve(double tolerance) const
  {
    if (!(std::isfinite(tolerance) && tolerance > 0.0))
      throw std::invalid_argument("Steady-state tolerance must be finite and positive");

    std::vector<double> values;
    {
      steady::Models models;
      auto           system = impl_->system;
      steady::addDevices(system, impl_->data, models);
      if (!system.free_inputs.empty())
      {
        const auto& v = system.variables[*system.free_inputs.begin()];
        throw std::invalid_argument("Cannot free " + v.name + ": expected an unfixed, disconnected tap or phase on an in-service branch");
      }
      for (const auto& [number, bus] : system.buses)
        if (bus.type == BusType::SLACK)
          for (auto id : {bus.vr, bus.vi})
          {
            auto& v = system.variables[id];
            if (!v.fixed)
              system.fix(id, v.seed.value_or(v.guess));
          }

      for (const auto& [id, guess] : impl_->guesses)
        system.variables[id].seed = guess;

      system.balance();
      values = system.solve(tolerance);
    }
    auto solved = impl_->data;
    impl_->write(solved, values);
    impl_->validate(solved, values);
    return {std::move(solved), std::move(values)};
  }
} // namespace GridKit::PhasorDynamics
