#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelConstruction.hpp>

#include "SteadyStateLayout.hpp"

namespace GridKit::PhasorDynamics
{
  struct SteadyState::Assembly
  {
    explicit Assembly(SteadyState& flow)
      : flow(flow)
    {
    }

    SteadyState& flow;
    using Node       = SignalNode<RealT, IdxT>;
    using ComponentT = Component<RealT, IdxT>;
    using Terminals  = std::span<BusBase<RealT, IdxT>* const>;
    using Binding    = void (Assembly::*)(ComponentT&, const DataT::DeviceDataT&, Terminals);

    struct Signal
    {
      IdxT        index;
      std::string producer;
    };

    std::map<const Node*, Signal> signals;
    std::map<IdxT, IdxT>          voltage_sources, voltage_inputs;
    std::map<IdxT, RealT>         output_guesses;

    IdxT portIndex(const Node* node, const std::string& name, bool output)
    {
      if (!node)
        return flow.variable(name, 0.0);
      auto [it, inserted] = signals.try_emplace(node);
      auto& signal        = it->second;
      if (inserted)
        signal.index = flow.variable(name, 0.0);
      if (output)
      {
        if (!signal.producer.empty())
          throw std::invalid_argument("Signal driven by both " + signal.producer + " and " + name);
        signal.producer = name;
      }
      return signal.index;
    }

    void operator()(const DataT& entry)
    {
      if (entry.freq_base != flow.data_.freq_base || entry.va_base != flow.data_.va_base)
        throw std::invalid_argument("Subsystem bases must match the system bases");
      std::set<IdxT> ids;
      for (const auto& signal : entry.signal)
        if (!ids.insert(signal.signal_id).second)
          throw std::invalid_argument("Duplicate signal in " + entry.id);
    }

    void operator()(BusBase<RealT, IdxT>& model, const DataT::BusDataT& b)
    {
      const auto                               number = b.bus_id;
      const auto                               label  = std::format("Bus {}", number);
      const GridKit::Model::InitialValueReader state(b, "Bus");
      const auto                               vr = flow.variable(label + ".Vr", state.readReal(BusInitialValues::Vr).value_or(1.0));
      const auto                               vi = flow.variable(label + ".Vi", state.readReal(BusInitialValues::Vi).value_or(0.0));
      using Type                                  = DataT::BusDataT::BusType;
      Bus bus{vr, vi, b.bus_type == Type::SLACK, {}, {}, {}};
      if (bus.slack)
        bus.currents.push_back({flow.variable(label + ".ir", 0.0), flow.variable(label + ".ii", 0.0)});
      auto port = [&](const auto& ports, auto key, bool output)
      {
        const auto* node = ports[key].node();
        if (!node)
          throw std::invalid_argument(label + ": missing " + std::string(Utilities::enum_name(key)));
        return portIndex(node, label + "." + std::string(Utilities::enum_name(key)), output);
      };
      if (b.bus_type == Type::SIGNAL_VOLTAGE_IN || b.bus_type == Type::SIGNAL_VOLTAGE_OUT)
      {
        const bool          receive = b.bus_type == Type::SIGNAL_VOLTAGE_IN;
        std::array<IdxT, 2> currents{};
        if (receive)
          bus.current_outputs.emplace();
        for (size_t axis = 0; axis < 2; ++axis)
        {
          const auto voltage = axis ? vi : vr;
          const auto row     = label + (axis ? ".vi" : ".vr");
          if (receive)
          {
            auto&      ports  = static_cast<BusSignalVoltageIn<RealT, IdxT>&>(model).getPorts();
            const auto signal = port(ports.in, axis ? BusSignalInputs::vi : BusSignalInputs::vr, false);
            flow.specification(row, Specification::voltage, {voltage, signal});
            if (!axis)
              voltage_inputs[number] = signal;
            const auto key = axis ? BusSignalOutputs::ii : BusSignalOutputs::ir;
            if (ports.out[key])
              (*bus.current_outputs)[axis] = port(ports.out, key, true);
          }
          else
          {
            auto& ports    = static_cast<BusSignalVoltageOut<RealT, IdxT>&>(model).getPorts();
            currents[axis] = port(ports.in, axis ? BusSignalInputs::ii : BusSignalInputs::ir, false);
            const auto key = axis ? BusSignalOutputs::vi : BusSignalOutputs::vr;
            if (ports.out[key])
            {
              const auto signal = port(ports.out, key, true);
              flow.specification(row, Specification::voltage, {signal, voltage});
              if (!axis)
                voltage_sources[signal] = number;
            }
          }
        }
        if (!receive)
          bus.currents.push_back(currents);
      }
      if (!flow.buses_.emplace(number, std::move(bus)).second)
        throw std::invalid_argument(label + ": duplicate bus number");
    }

    void operator()(ComponentT& model, const DataT::DeviceDataT& device, Terminals terminals)
    {
      const auto& table = bindings();
      const auto  it    = table.find(device.device_class);
      if (it == table.end())
        throw std::invalid_argument(device.label() + ": no steady-state model for class " + device.device_class);
      (this->*(it->second))(model, device, terminals);
    }

    /// Steady-state binding of each built-in device class
    static const std::map<std::string_view, Binding, std::less<>>& bindings()
    {
      static const auto table = []
      {
        std::map<std::string_view, Binding, std::less<>> result;
        ComponentLibrary<RealT, IdxT>::forEach(
            [&]<class Model, class Data>(std::type_identity<Model>, std::type_identity<Data>, const auto& manifest)
            { result.emplace(manifest.class_name, &Assembly::bind<Model, Data>); });
        return result;
      }();
      return table;
    }

    template <class Model, class Data>
    void bind(ComponentT& component, const DataT::DeviceDataT& device, Terminals terminals)
    {
      auto&       model = dynamic_cast<Model&>(component);
      const auto  entry = componentData<Data>(device);
      const auto& id    = entry.disambiguation_string;
      if (id.empty() || !flow.fields_.try_emplace(id).second)
        throw std::invalid_argument("Missing or duplicate device id: " + id);
      auto& fields = flow.fields_.at(id);
      auto  ports  = [&](const auto& group, bool output)
      {
        std::vector<IdxT> indices;
        for (auto key : Utilities::enum_values<typename std::decay_t<decltype(group)>::SignalVariableT>())
        {
          const std::string name(Utilities::enum_name(key));
          const auto        index = portIndex(group[key].node(), id + "." + name, output);
          fields.emplace(name, index);
          indices.push_back(index);
        }
        return indices;
      };
      std::vector<IdxT> inputs, outputs, buses;
      if constexpr (requires { model.getPorts(); })
      {
        inputs  = ports(model.getPorts().in, false);
        outputs = ports(model.getPorts().out, true);
      }
      for (const auto* bus : terminals)
      {
        if (!bus)
          throw std::invalid_argument(id + ": missing terminal bus");
        buses.push_back(bus->busID());
      }
      SteadyStateLayout layout(flow, id, std::move(buses), std::move(outputs), std::move(inputs));
      bindSteadyState(layout, model, entry);
      const GridKit::Model::InitialValueReader state(entry, "SteadyState");
      for (auto key : Utilities::enum_values<typename Data::InitialValues>())
      {
        const auto name = Utilities::enum_name(key);
        if (auto it = fields.find(name); it != fields.end())
          if (auto value = state.readReal(key))
          {
            flow.guesses_[it->second] = *value;
            if (Utilities::enum_cast<typename Data::SignalOutputs>(name))
              output_guesses[it->second] = *value;
          }
      }
    }
  };

  SteadyState::SteadyState(const DataT& data)
    : data_(data)
  {
    if (!(data.va_base > 0.0 && data.freq_base > 0.0))
    {
      throw std::invalid_argument("System power and frequency bases must be positive");
    }
    Assembly assembly(*this);
    system_.reset(new SystemModel<RealT, IdxT>(data, {}, assembly));
    for (const auto& [node, signal] : assembly.signals)
      if (signal.producer.empty())
        throw std::invalid_argument(std::format("Signal {} has no producer", node->signalId()));
    for (const auto& [number, signal] : assembly.voltage_inputs)
    {
      if (auto it = assembly.voltage_sources.find(signal); it != assembly.voltage_sources.end())
        connectBuses(number, it->second);
      else
        angle_references_.insert(number);
    }
    for (const auto& [index, value] : assembly.output_guesses)
      guesses_[index] = value;
    for (const auto& [number, bus] : buses_)
    {
      for (IdxT axis = 0; axis < 2; ++axis)
      {
        std::vector<IdxT> currents;
        for (const auto& terminal : bus.currents)
        {
          currents.push_back(terminal[axis]);
        }
        const auto output = bus.current_outputs ? (*bus.current_outputs)[axis] : std::nullopt;
        if (bus.current_outputs && !output)
          continue;
        auto variables = currents;
        if (output)
          variables.push_back(*output);
        specification(std::format("Bus {} sum of {}", number, axis ? "ii" : "ir"), Specification::current, std::move(variables), output ? -1.0 : 1.0);
      }
    }
  }

  SteadyState::~SteadyState() = default;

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
      if (const auto it = fields_.at(device).find(name); it != fields_.at(device).end())
        return it->second;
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

  void SteadyState::fix(IdxT variable, RealT value)
  {
    auto& fixed = fixed_.at(variable);
    if (!std::isfinite(value) || (fixed && *fixed != value))
    {
      throw std::invalid_argument("Invalid or conflicting specification for " + names_[variable]);
    }
    fixed = value;
  }

  void SteadyState::voltageMagnitude(IdxT number, RealT magnitude)
  {
    if (!(magnitude > 0 && std::isfinite(magnitude)))
    {
      throw std::invalid_argument("Voltage magnitude must be finite and positive");
    }
    const auto& b = buses_.at(number);
    specification(std::format("Bus {}.Vm", number), Specification::magnitude, {b.vr, b.vi}, magnitude);
  }

  void SteadyState::voltageAngle(IdxT number, RealT radians)
  {
    const auto& b = buses_.at(number);
    const auto  c = std::cos(radians), s = std::sin(radians);
    specification(std::format("Bus {} voltage angle", number), Specification::angle, {b.vr, b.vi}, c, s);
    angle_references_.insert(number);
  }

  void SteadyState::activePower(const std::string& device, RealT p)
  {
    const auto t = power_terminals_.at(device);
    specification(device + ".p", Specification::active, {t.vr, t.vi, t.ir, t.ii}, p);
  }

  void SteadyState::reactivePower(const std::string& device, RealT q)
  {
    const auto t = power_terminals_.at(device);
    specification(device + ".q", Specification::reactive, {t.vr, t.vi, t.ir, t.ii}, q);
  }

  void SteadyState::shareReactivePower(const std::string& first, const std::string& second, RealT fraction)
  {
    const auto a = power_terminals_.at(first), b = power_terminals_.at(second);
    if (a.vr != b.vr || first == second || !(fraction >= 0 && fraction <= 1))
    {
      throw std::invalid_argument("Reactive sharing requires two machines at the same bus and a fraction in [0,1]");
    }
    specification(first + "/" + second + ".q", Specification::share, {a.vr, a.vi, a.ir, a.ii, b.ir, b.ii}, fraction);
  }

  void SteadyState::writeValues(DataT& data, Values x) const
  {
    for (auto& entry : data.bus)
    {
      const auto& b                              = buses_.at(entry.bus_id);
      entry.initial_values[BusInitialValues::Vr] = x[b.vr];
      entry.initial_values[BusInitialValues::Vi] = x[b.vi];
    }
    const auto& registry = ComponentRegistry<RealT, IdxT>::instance();
    for (auto& device : data.devices)
    {
      const auto& fields = fields_.at(device.disambiguation_string);
      for (const auto name : registry.at(device.device_class).initial_values)
      {
        if (auto it = fields.find(name); it != fields.end())
        {
          device.initial_values[std::string(name)] = x[it->second];
        }
      }
    }
    for (auto& child : data.subsystems)
    {
      writeValues(child, x);
    }
  }
} // namespace GridKit::PhasorDynamics
