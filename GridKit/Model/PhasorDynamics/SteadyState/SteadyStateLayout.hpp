#pragma once

#include <GridKit/Model/DataReader.hpp>

#include "SteadyState.hpp"

namespace GridKit::PhasorDynamics
{
  enum class Specification
  {
    current,
    voltage,
    magnitude,
    angle,
    active,
    reactive,
    share
  };

  /// A component's boundary variables and equations in local port order.
  struct SteadyStateBlock
  {
    using Indices = std::vector<size_t>;

    struct Row
    {
      std::string name;
      Indices     variables;
      bool        enabled{true};
    };

    std::string      check;
    Indices          y, wb, ws;
    std::vector<Row> rows;

    virtual ~SteadyStateBlock() = default;

    virtual bool valid(const double* y, const double* wb, const double* ws) const               = 0;
    virtual void residual(const double* y, const double* wb, const double* ws, double* f) const = 0;

    virtual void jacobian(const size_t* equations, const size_t* outputs, const size_t* buses, const size_t* inputs, const double* y, const double* wb, const double* ws, size_t* rows, size_t* cols, double* values, size_t& nnz) = 0;
  };

  class SteadyStateLayout
  {
  public:
    using Indices = SteadyStateBlock::Indices;

    SteadyStateLayout(SteadyState& flow, std::string id, Indices buses, Indices outputs, Indices inputs)
      : flow_(flow), id_(std::move(id)), buses_(std::move(buses)), outputs_(std::move(outputs)), inputs_(std::move(inputs))
    {
    }

    template <class Port>
    size_t field(Port key) const
    {
      return flow_.field(id_, key);
    }

    template <class Data, class Port>
    void requireConnection(const Data& data, Port key) const
    {
      if constexpr (std::is_same_v<Port, typename Data::SignalInputs>)
      {
        if (data.signal_inputs.contains(key))
          return;
      }
      else if (data.signal_outputs.contains(key))
        return;
      throw std::invalid_argument(id_ + ": missing connection for " + std::string(Utilities::enum_name(key)));
    }

    template <class Data, class Port>
    void fixWhenDisconnected(const Data& data, Port port, double fallback = 0.0)
    {
      if (data.signal_inputs.contains(port))
        return;
      const Model::InitialValueReader reader(data, id_.c_str());
      const auto                      key = Utilities::enum_cast<typename Data::InitialValues>(Utilities::enum_name(port));
      fix(field(port), key ? reader.readReal(*key).value_or(fallback) : fallback);
    }

    size_t bus(size_t terminal) const
    {
      return buses_.at(terminal);
    }

    size_t voltage(size_t terminal, BusInitialValues axis) const
    {
      return flow_.bus(bus(terminal), axis);
    }

    SteadyState::Terminal terminal(size_t index, std::string_view ir, std::string_view ii, bool power = false)
    {
      auto t = flow_.terminal(bus(index), id_, ir, ii);
      if (power)
        flow_.power_terminals_.emplace(id_, t);
      return t;
    }

    void connectBuses()
    {
      flow_.connectBuses(bus(0), bus(1));
    }

    void guess(size_t i, double value)
    {
      flow_.guess(i, value);
    }

    void fix(size_t i, double value)
    {
      flow_.fix(i, value);
    }

    void check(std::string message)
    {
      flow_.blocks_.back()->check = id_ + ": " + message;
    }

    template <class Equations, class Model>
    void component(Model& model, Indices currents = {}, std::vector<Indices> dependencies = {}, std::vector<bool> enabled = {});

  private:
    SteadyState& flow_;
    std::string  id_;
    Indices      buses_, outputs_, inputs_;
  };

} // namespace GridKit::PhasorDynamics
