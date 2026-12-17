#pragma once

#include <array>
#include <format>
#include <map>
#include <set>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

#include "Equation.hpp"
#include "SteadyState.hpp"

namespace GridKit::PhasorDynamics::steady
{
  struct Variable
  {
    std::string           name;
    double                guess{};
    std::optional<double> seed;
    std::optional<double> fixed;

    double value() const
    {
      return fixed.value_or(seed.value_or(guess));
    }
  };

  struct Line
  {
    size_t from, to;
    double x;
    size_t tap, phase; ///< Indices of the branch input signals.
  };

  struct Bus
  {
    size_t                                vr, vi;
    SteadyState::DataT::BusDataT::BusType type;
    std::vector<std::array<size_t, 2>>    currents;
    std::array<std::optional<size_t>, 2>  outputs;
    std::vector<size_t>                   neighbors;
  };

  struct System
  {
    std::vector<Variable>                                             variables;
    std::map<size_t, Bus>                                             buses;
    std::map<std::string, std::map<std::string, size_t, std::less<>>> fields;
    std::map<std::string, size_t>                                     terminals;
    std::map<std::string, double>                                     active_power;
    std::set<size_t>                                                  free_inputs;
    std::vector<Line>                                                 lines;
    std::map<size_t, double>                                          angles;
    std::vector<Equation>                                             equations;

    size_t                   variable(std::string name, double guess = 0.0);
    void                     fix(size_t index, double value);
    void                     connect(size_t a, size_t b);
    void                     balance();
    std::map<size_t, double> referenceAngles();
    void                     guessVoltageAngles(const std::map<size_t, double>& reference);
    std::vector<double>      solve(double tolerance);
  };

  using Models = std::vector<std::unique_ptr<Component<double, size_t>>>;
  void addDevices(System& system, const SteadyState::DataT& data, Models& models);

  /// Resolve the arguments of a device equation in the shared boundary vector.
  template <class Data>
  class ComponentState
  {
    using V = typename Data::InitialValues;
    System&                                                          system_;
    const std::string&                                               id_;
    Utilities::EnumMap<V, size_t>                                    fields_;
    Utilities::EnumMap<V, bool>                                      connected_;
    std::array<size_t, Utilities::enum_size<typename Data::Buses>()> buses_;

    size_t index(V key) const
    {
      return fields_[key];
    }

    size_t index(size_t coordinate) const
    {
      return coordinate;
    }

  public:
    ComponentState(System& system, const Data& data)
      : system_(system), id_(data.disambiguation_string)
    {
      const auto& fields = system.fields.at(id_);
      for (auto key : Utilities::enum_values<V>())
      {
        const auto name = Utilities::enum_name(key);
        if (name != "in_service")
          fields_[key] = fields.at(std::string(name));
      }
      for (const auto& [port, id] : data.signal_inputs)
        connected_[Utilities::enum_cast<V>(Utilities::enum_name(port)).value()] = true;
      for (const auto& [port, id] : data.signal_outputs)
        connected_[Utilities::enum_cast<V>(Utilities::enum_name(port)).value()] = true;
      for (auto key : Utilities::enum_values<typename Data::Buses>())
        buses_[static_cast<size_t>(key)] = data.buses.at(key);
    }

    bool local(V key) const
    {
      return !connected_[key] && !system_.variables[index(key)].fixed;
    }

    void requireConnection(V key) const
    {
      if (!connected_[key])
        throw std::invalid_argument(std::format("{}.{} requires a connection", id_, Utilities::enum_name(key)));
    }

    void fix(V key, double value)
    {
      system_.fix(index(key), value);
    }

    void guess(V key, double value)
    {
      auto& v = system_.variables[index(key)];
      if (!v.seed)
        v.guess = value;
    }

    void defaultInput(V key, double fallback)
    {
      if (local(key))
        fix(key, system_.variables[index(key)].seed.value_or(fallback));
    }

    void adjustableInput(V key, double fallback)
    {
      if (local(key) && system_.free_inputs.erase(index(key)))
        guess(key, fallback);
      else
        defaultInput(key, fallback);
    }

    std::array<size_t, 2> voltage(size_t terminal = 0) const
    {
      const auto& bus = system_.buses.at(buses_.at(terminal));
      return {bus.vr, bus.vi};
    }

    Bus& terminal(size_t terminal, V ir, V ii)
    {
      auto& bus = system_.buses.at(buses_.at(terminal));
      bus.currents.push_back({index(ir), index(ii)});
      return bus;
    }

    void connectBuses(size_t first, size_t second, double x, V tap, V phase)
    {
      const auto from = buses_.at(first);
      const auto to   = buses_.at(second);
      system_.connect(from, to);
      system_.lines.push_back({from, to, x, index(tap), index(phase)});
    }

    template <class Function, class... Keys>
    void add(std::string_view name, Function fn, Keys... keys)
    {
      system_.equations.push_back(equation(std::format("{}.{}", id_, name), fn, index(keys)...));
    }

    template <class Function>
    void machine(Function equilibrium)
    {
      const auto& t = terminal(0, V::ir, V::ii);
      fix(V::speed, 0.0);
      add("mechanical", [equilibrium](double pmech, double vr, double vi, double ir, double ii)
          { return pmech - equilibrium(vr, vi, ir, ii).pmech; },
          V::pmech,
          t.vr,
          t.vi,
          V::ir,
          V::ii);
      add("field", [equilibrium](double efd, double vr, double vi, double ir, double ii)
          { return efd - equilibrium(vr, vi, ir, ii).efd; },
          V::efd,
          t.vr,
          t.vi,
          V::ir,
          V::ii);
    }
  };
} // namespace GridKit::PhasorDynamics::steady
