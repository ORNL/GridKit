#pragma once

#include <format>
#include <map>
#include <memory>

#include <GridKit/Model/Gas/Junction/Junction.hpp>
#include <GridKit/Model/Gas/Pipe/Pipe.hpp>
#include <GridKit/Model/Gas/Reservoir/Reservoir.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

#include "SystemModel.hpp"

namespace GridKit::Gas
{
  template <typename RealT, typename IdxT>
  static auto baseData(const SystemModelData<RealT, IdxT>& data)
  {
    PhasorDynamics::SystemModelData<RealT, IdxT> system;
    system.signal = data.signal;
    return system;
  }

  template <typename scalar_type, typename index_type>
  SystemModel<scalar_type, index_type>::SystemModel(const DataT& data)
    : BaseT(baseData(data))
  {
    if (data.pipe.empty())
    {
      throw std::invalid_argument("A gas network requires at least one pipe");
    }

    std::map<std::string, Node<ScalarT, IdxT>*> nodes;
    const auto                                  add_node = [&](const auto& spec, auto node)
    {
      if (!nodes.emplace(spec.disambiguation_string, node.get()).second)
      {
        throw std::invalid_argument("Duplicate gas node ID: " + spec.disambiguation_string);
      }
      for (const auto& [output, id] : spec.signal_outputs)
      {
        auto* signal = this->getSignalNode(id);
        if (signal->assigned())
        {
          throw std::invalid_argument(std::format("{}: signal {} already has an output", spec.label(), id));
        }
        node->getPorts().out[output].connect(signal);
      }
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
    for (const auto& spec : data.pipe)
    {
      auto pipe = std::make_unique<Pipe<ScalarT, IdxT>>(data.pressure_base, data.mass_flow_base, spec);
      for (auto end : Utilities::enum_values<PipeNodes>())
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
        pipe->connect(end, *node->second);
      }
      addComponent(pipe.get(), spec.label());
      pipe.release();
    }
  }
} // namespace GridKit::Gas
