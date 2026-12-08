#include <filesystem>
#include <fstream>
#include <iostream>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace
{
  using namespace GridKit::PhasorDynamics;
  using json = nlohmann::ordered_json;

  void collectState(json& state, const SteadyState::DataT& data)
  {
    auto fields = [](const auto& bus)
    {
      auto result = json::object();
      for (const auto& [key, value] : bus.initial_values)
      {
        std::visit([&](const auto& v)
                   { result[GridKit::Utilities::enum_name(key)] = v; },
                   value);
      }
      return result;
    };
    for (const auto& bus : data.bus)
    {
      state["buses"][std::to_string(bus.bus_id)] = fields(bus);
    }
    for (const auto& device : data.devices)
    {
      auto& fields = state["devices"][device.disambiguation_string] = json::object();
      for (const auto& [name, value] : device.initial_values)
      {
        std::visit([&](const auto& v)
                   { fields[name] = v; },
                   value);
      }
    }
    for (const auto& subsystem : data.subsystems)
    {
      collectState(state, subsystem);
    }
  }

  json solveStudy(const std::filesystem::path& path)
  {
    std::ifstream stream(path);
    if (!stream)
    {
      throw std::runtime_error("Could not open study: " + path.string());
    }
    const auto study     = json::parse(stream);
    const auto directory = path.parent_path();
    auto       data      = parseSystemModelData(directory / study.at("system_model_file").get<std::string>());
    if (study.contains("state_file"))
    {
      applyState(directory / study.at("state_file").get<std::string>(), data);
    }
    SteadyState flow(data);
    for (const auto& [name, entries] : study.items())
    {
      if (name == "system_model_file" || name == "state_file")
      {
        continue;
      }
      if ((name != "fix" && name != "target" && name != "reactive_sharing") || !entries.is_array())
      {
        throw std::invalid_argument("Invalid steady-state specification: " + name);
      }
      for (const auto& entry : entries)
      {
        if (name == "reactive_sharing")
        {
          flow.shareReactivePower(entry.at("first"), entry.at("second"), entry.at("fraction"));
          continue;
        }
        const auto field = entry.at("field").get<std::string>();
        const auto value = entry.at("value").get<double>();
        if (entry.contains("bus") == entry.contains("device"))
        {
          throw std::invalid_argument("Specify one bus or device for " + field);
        }
        if (entry.contains("bus"))
        {
          const auto bus = entry.at("bus").get<size_t>();
          if (name == "fix" && (field == "Vr" || field == "Vi"))
          {
            flow.fix(flow.bus(bus, field == "Vr" ? BusInitialValues::Vr : BusInitialValues::Vi), value);
          }
          else if (name == "target" && field == "Vm")
          {
            flow.voltageMagnitude(bus, value);
          }
          else if (name == "target" && field == "angle")
          {
            flow.voltageAngle(bus, value);
          }
          else
          {
            throw std::invalid_argument("Unknown bus specification: " + field);
          }
        }
        else
        {
          const auto id = entry.at("device").get<std::string>();
          if (name == "fix")
          {
            flow.fix(flow.field(id, field), value);
          }
          else if (field == "p")
          {
            flow.activePower(id, value);
          }
          else if (field == "q")
          {
            flow.reactivePower(id, value);
          }
          else
          {
            throw std::invalid_argument("Unknown device target: " + field);
          }
        }
      }
    }
    json state = {{"header", {{"format_version", 0.2}, {"format_revision", 0}}},
                  {"buses", json::object()},
                  {"devices", json::object()}};
    collectState(state, flow.solve().data);
    return state;
  }
} // namespace

int main(int argc, char** argv)
{
  if (argc != 2)
  {
    std::cerr << "Usage: SteadyState <study.json>\n";
    return 1;
  }
  GridKit::Utilities::Logger::setOutput(std::cerr);
  try
  {
    std::cout << solveStudy(argv[1]).dump(2) << '\n';
    return std::cout ? 0 : 1;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
