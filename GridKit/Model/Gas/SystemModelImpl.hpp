#pragma once

#include <format>
#include <map>
#include <memory>

#include <GridKit/Model/Gas/Compressor/Compressor.hpp>
#include <GridKit/Model/Gas/Injection/Injection.hpp>
#include <GridKit/Model/Gas/Junction/Junction.hpp>
#include <GridKit/Model/Gas/Pipe/Pipe.hpp>
#include <GridKit/Model/Gas/Reservoir/Reservoir.hpp>
#include <GridKit/Model/Gas/TradingHub/TradingHub.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV1/Ggov1.hpp>

#include "SystemModel.hpp"

namespace GridKit::Gas
{
  template <typename RealT, typename IdxT>
  static auto baseData(const SystemModelData<RealT, IdxT>& data)
  {
    PhasorDynamics::SystemModelData<RealT, IdxT> system;
    system.signal          = data.signal;
    system.constant_source = data.constant_source;
    return system;
  }

  template <typename scalar_type, typename index_type>
  SystemModel<scalar_type, index_type>::SystemModel(const DataT& data)
    : BaseT(baseData(data))
  {
    addNetwork(data);
  }

  template <typename scalar_type, typename index_type>
  SystemModel<scalar_type, index_type>::SystemModel(const CoupledSystemModelData& data)
    : BaseT(data.electrical)
  {
    addNetwork(data.gas.value());
  }

  template <typename scalar_type, typename index_type>
  void SystemModel<scalar_type, index_type>::addNetwork(const DataT& data)
  {
    if (data.pipe.empty())
    {
      throw std::invalid_argument("A gas network requires at least one pipe");
    }

    std::map<std::string, Node<ScalarT, IdxT>*> nodes;
    const auto                                  connect_signals = [&](const auto& spec, auto& component)
    {
      for (const auto& [input, id] : spec.signal_inputs)
      {
        component.getPorts().in[input].connect(this->getSignalNode(id));
      }
      for (const auto& [output, id] : spec.signal_outputs)
      {
        auto* signal = this->getSignalNode(id);
        if (signal->assigned())
        {
          throw std::invalid_argument(std::format("{}: signal {} already has an output", spec.label(), id));
        }
        component.getPorts().out[output].connect(signal);
      }
    };
    const auto add_node = [&](const auto& spec, auto node)
    {
      if (!nodes.emplace(spec.disambiguation_string, node.get()).second)
      {
        throw std::invalid_argument("Duplicate gas node ID: " + spec.disambiguation_string);
      }
      connect_signals(spec, *node);
      addComponent(node.get(), spec.label());
      node.release();
    };
    for (const auto& spec : data.reservoir)
    {
      add_node(spec, std::make_unique<Reservoir<ScalarT, IdxT>>(spec));
    }
    for (const auto& spec : data.junction)
    {
      add_node(spec, std::make_unique<Junction<ScalarT, IdxT>>(spec));
    }
    for (const auto& spec : data.trading_hub)
    {
      add_node(spec, std::make_unique<TradingHub<ScalarT, IdxT>>(spec));
    }

    // Build compressor chains from suction to discharge, regardless of case order.
    std::vector<const CompressorData<RealT, IdxT>*> pending;
    for (const auto& spec : data.compressor)
    {
      pending.push_back(&spec);
    }
    const auto add_compressor = [&](const auto* spec)
    {
      const auto suction = nodes.find(spec->nodes[CompressorNodes::node]);
      if (suction == nodes.end())
      {
        return false;
      }
      add_node(*spec, std::make_unique<Compressor<ScalarT, IdxT>>(*suction->second, *spec));
      return true;
    };
    while (!pending.empty())
    {
      if (std::erase_if(pending, add_compressor) == 0)
      {
        throw std::invalid_argument(pending.front()->label() + ": unknown suction node or compressor cycle");
      }
    }

    const auto lookup_node = [&](const auto& spec, auto end) -> Node<ScalarT, IdxT>&
    {
      const auto& id = spec.nodes[end];
      if (id.empty())
      {
        throw std::invalid_argument(std::format("{}: {} is required", spec.label(), Utilities::enum_name(end)));
      }
      const auto node = nodes.find(id);
      if (node == nodes.end())
      {
        throw std::invalid_argument(std::format("{}: unknown {} '{}'", spec.label(), Utilities::enum_name(end), id));
      }
      return *node->second;
    };
    for (const auto& spec : data.pipe)
    {
      auto pipe = std::make_unique<Pipe<ScalarT, IdxT>>(data.pressure_base, data.mass_flow_base, spec);
      for (auto end : Utilities::enum_values<PipeNodes>())
      {
        pipe->connect(end, lookup_node(spec, end));
      }
      addComponent(pipe.get(), spec.label());
      pipe.release();
    }
    for (const auto& spec : data.injection)
    {
      auto injection = std::make_unique<Injection<ScalarT, IdxT>>(lookup_node(spec, InjectionNodes::node), spec);
      connect_signals(spec, *injection);
      addComponent(injection.get(), spec.label());
      injection.release();
    }
  }

  template <typename scalar_type, typename index_type>
  int SystemModel<scalar_type, index_type>::initialize()
  {
    const int status = BaseT::initialize();
    if (status != 0)
    {
      return status;
    }

    // All pipe flows and pressure-limited deliveries are now available.
    for (IdxT i = 0; i < this->numComponents(); ++i)
    {
      auto* component = this->getComponent(i);
      if (auto* junction = dynamic_cast<Junction<ScalarT, IdxT>*>(component))
      {
        junction->initializePressureRate();
      }
      else if (auto* governor = dynamic_cast<PhasorDynamics::Governor::Ggov1<ScalarT, IdxT>*>(component);
               governor && !governor->initialFuelMatches())
      {
        throw std::invalid_argument(this->getComponentLabel(i) + ": initial delivered fuel does not match the requested flow");
      }
    }
    return 0;
  }
} // namespace GridKit::Gas
