/**
 * @file PartitionTexasTD.cpp
 * @brief Split the one-record-per-line TexasTD files at the substation transformers.
 */
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Utilities/Parallel.hpp>

#include "PartitionCosts.hpp"
#include "TexasTD.hpp"

namespace
{
  using namespace GridKit::EMT::TexasTD;
  namespace fs = std::filesystem;

  constexpr unsigned FIRST_DISTRIBUTION = 10000000;
  using PartId                          = uint16_t;
  constexpr PartId MISSING              = std::numeric_limits<PartId>::max();

  // Consume the export's single-record lines in bounded batches, in input order.
  template <typename Visit>
  void records(std::istream& input, char close, const Visit& visit)
  {
    constexpr size_t         batch = 8192;
    std::vector<std::string> lines(batch);
    std::vector<json>        objects(batch);
    bool                     done = false;
    while (!done)
    {
      size_t n = 0;
      while (n < batch)
      {
        auto& line = lines[n];
        if (!std::getline(input, line) || line.empty())
        {
          throw std::invalid_argument("Truncated TexasTD section");
        }
        if (line.front() == close)
        {
          done = true;
          break;
        }
        if (line.back() == ',')
        {
          line.pop_back();
        }
        ++n;
      }
      GridKit::Utilities::parallelFor(n,
                                      64,
                                      [&](size_t i)
                                      {
                                        const auto& line = lines[i];
                                        objects[i]       = close == ']' ? json::parse(line) : json::parse("{" + line + "}");
                                      });
      for (size_t i = 0; i < n; ++i)
      {
        visit(objects[i], lines[i]);
      }
    }
  }

  // Preserve the bus numbering. Only small integer indices survive either pass.
  struct Network
  {
    std::vector<unsigned>        parent;
    std::vector<uint8_t>         width;
    std::map<unsigned, unsigned> attachments;
    size_t                       buses{}, devices{};

    void add(const json& bus)
    {
      const auto i      = bus.at("number").get<unsigned>();
      const auto phases = bus.at("params").at("N").get<unsigned>();
      if (i == 0 || i > 40000000 || phases == 0 || phases > 3)
      {
        throw std::invalid_argument("Invalid TexasTD bus");
      }
      if (parent.size() <= i)
      {
        parent.resize(size_t{i} + 1);
        width.resize(parent.size());
      }
      if (parent[i])
      {
        throw std::invalid_argument("Duplicate bus " + std::to_string(i));
      }
      parent[i] = i;
      width[i]  = static_cast<uint8_t>(phases);
      ++buses;
    }

    unsigned root(unsigned i)
    {
      if (i >= parent.size() || !parent[i])
      {
        throw std::invalid_argument("Missing bus " + std::to_string(i));
      }
      while (parent[i] != i)
      {
        parent[i] = parent[parent[i]];
        i         = parent[i];
      }
      return i;
    }

    void connect(const json& device)
    {
      ++devices;
      unsigned first = 0, shared = 0;
      for (const auto& [port, value] : device.at("ports").items())
      {
        if (!port.starts_with("bus"))
        {
          continue;
        }
        const auto bus            = value.get<unsigned>();
        const auto representative = root(bus);
        if (bus < FIRST_DISTRIBUTION)
        {
          shared = bus;
        }
        else if (first)
        {
          parent[representative] = root(first);
        }
        else
        {
          first = bus;
        }
      }
      if (first && shared)
      {
        if (device.at("class") != "Transformer" || !attachments.emplace(first, shared).second)
        {
          throw std::invalid_argument("Invalid substation connection");
        }
      }
    }
  };

  // Numeric device ids dominate the export. Index their suffixes without storing
  // a string per device. All other ids (including compound names) are exact keys.
  struct DeviceIndex
  {
    struct Assignment
    {
      PartId part{MISSING};
      bool   third{};
    };

    std::array<std::vector<Assignment>, 3> numeric;
    std::map<std::string, Assignment>      other;

    Assignment& operator[](const std::string& id)
    {
      constexpr std::array<std::string_view, 3> names{"line_", "load_", "transformer_"};
      for (size_t i = 0; i < names.size(); ++i)
      {
        if (!id.starts_with(names[i]))
        {
          continue;
        }
        const char* begin  = id.data() + names[i].size();
        const char* end    = id.data() + id.size();
        unsigned    n      = 0;
        const auto  parsed = std::from_chars(begin, end, n);
        if (parsed.ec == std::errc{} && parsed.ptr == end && *begin != '0' && n <= 40000000)
        {
          auto& values = numeric[i];
          if (values.size() <= n)
          {
            values.resize(size_t{n} + 1);
          }
          return values[n];
        }
      }
      return other.try_emplace(id).first->second;
    }
  };

  // Fixed staging buffers avoid keeping thousands of descriptors open.
  struct File
  {
    fs::path    path;
    std::string buffer;
    size_t      count{};

    void append(std::string_view text)
    {
      buffer.append(text);
      if (buffer.size() >= 16384)
      {
        flush();
      }
    }

    void record(std::string_view text)
    {
      if (count++)
      {
        append(",\n");
      }
      append(text);
    }

    void flush()
    {
      std::ofstream out(path, std::ios::app);
      out.exceptions(std::ios::failbit | std::ios::badbit);
      out << buffer;
      out.close();
      buffer.clear();
    }
  };

  struct Part
  {
    unsigned shared{};
    File     model, state;
    size_t   buses{}, devices{};
  };

  void section(std::istream& in, std::string_view name)
  {
    std::string line;
    if (!std::getline(in, line) || line != name)
    {
      throw std::invalid_argument("Expected TexasTD section " + std::string(name));
    }
  }

  // A physical part can have several independent KLU blocks.
  void profile(const fs::path& path, std::span<char*> files)
  {
    using GridKit::Parallel::Cost;
    auto  plan  = json::parse(std::ifstream(path));
    auto& parts = plan.at("partitions");
    if (!parts.is_array() || parts.size() < 2 || parts.front().at("rank") != 0)
      throw std::invalid_argument("Expected transmission followed by feeders");
    std::map<fs::path, size_t> index;
    std::vector<Cost>          costs(parts.size());
    for (size_t i = 0; i < parts.size(); ++i)
    {
      auto file = path.parent_path() / parts[i].at("system_model_file").get<std::string>();
      if (!index.emplace(fs::absolute(file).lexically_normal(), i).second)
      {
        throw std::invalid_argument("Duplicate physical part");
      }
      if (i && parts[i].contains("rank"))
        throw std::invalid_argument("TexasTD feeder placement is determined at launch");
    }
    std::set<fs::path> seen;
    for (const auto file : files)
    {
      if (!seen.insert(fs::canonical(file)).second)
        throw std::invalid_argument("Repeated rank cost file");
      const auto measurements = json::parse(std::ifstream(file));
      for (const auto& block : measurements)
      {
        const auto value = GridKit::EMT::measuredCost(block);
        value.validate();
        auto& cost          = costs.at(index.at(block.at("system_model_file").get<std::string>()));
        cost.fill          += value.fill;
        cost.bytes         += value.bytes;
        cost.solve_seconds += value.solve_seconds;
      }
    }
    for (size_t i = 0; i < parts.size(); ++i)
    {
      if (i && costs[i].fill == 0)
        throw std::invalid_argument("Missing KLU costs for " + parts[i].at("system_model_file").get<std::string>());
      parts[i]["cost"] = {{"fill", costs[i].fill}, {"bytes", costs[i].bytes}, {"solve_seconds", costs[i].solve_seconds}};
      GridKit::EMT::partitionCost(parts[i]).validate();
    }
    std::cout << plan.dump(1) << '\n';
  }

  void split(const fs::path& model, const fs::path& initial, const fs::path& directory)
  {
    if (fs::exists(directory))
      throw std::invalid_argument("Use a new output directory");
    std::ifstream input(model), state(initial);
    std::string   header, params, frequency;
    std::getline(input, header);
    std::getline(input, params);
    std::getline(state, frequency);
    if (!header.starts_with("{\"header\":") || !params.starts_with("\"params\":") || !frequency.starts_with("{\"frequency\":"))
    {
      throw std::invalid_argument("Expected the TexasTD case and state export");
    }
    const auto   bases = json::parse("{" + params.substr(0, params.size() - 1) + "}").at("params");
    Transmission transmission(bases.at("va_base"), bases.at("freq_base"));
    section(input, "\"buses\":[");
    const auto start = input.tellg();
    Network    net;
    records(input, ']', [&](const json& bus, const auto&)
            { net.add(bus); });
    section(input, "\"devices\":[");
    records(input, ']', [&](const json& device, const auto&)
            { net.connect(device); });
    std::vector<Part>                       parts(1);
    std::map<unsigned, PartId>              owner;
    std::map<unsigned, std::vector<PartId>> copies;
    for (auto [secondary, primary] : net.attachments)
    {
      if (parts.size() >= MISSING)
      {
        throw std::overflow_error("Too many distribution networks");
      }
      const auto index = static_cast<PartId>(parts.size());
      if (!owner.emplace(net.root(secondary), index).second)
      {
        throw std::invalid_argument("Multiple transformers feed the same network");
      }
      copies[primary].push_back(index);
      parts.emplace_back().shared = primary;
    }
    if (parts.size() < 2)
      throw std::invalid_argument("TexasTD needs at least one distribution network");
    std::vector<PartId> bus_part(net.parent.size(), MISSING);
    for (unsigned bus = 1; bus < net.parent.size(); ++bus)
    {
      if (!net.parent[bus])
      {
        continue;
      }
      bus_part[bus] = bus < FIRST_DISTRIBUTION ? 0 : owner.at(net.root(bus));
    }
    std::vector<unsigned>().swap(net.parent);
    std::cout << net.buses << " buses, " << net.devices << " devices, " << owner.size() << " networks, " << copies.size() << " interface buses" << std::endl;
    if (!fs::create_directory(directory))
    {
      throw std::invalid_argument("Use a new output directory");
    }
    for (size_t i = 0; i < parts.size(); ++i)
    {
      auto&      part = parts[i];
      const auto name = i ? "network" + std::to_string(i) : "transmission";
      part.model.path = directory / (name + ".case.json");
      part.state.path = directory / (name + ".state.json");
      part.model.append("{" + params + "\n\"buses\":[\n");
      part.state.append(frequency + "\n\"buses\":{\n");
    }

    input.seekg(start);
    records(input,
            ']',
            [&](json& bus, const std::string&)
            {
              const auto id = bus.at("number").get<unsigned>();
              if (id < FIRST_DISTRIBUTION)
                transmission.bus(bus);
              Transmission::convertRecord(bus);
              const auto line = bus.dump();
              parts[bus_part[id]].model.record(line);
              if (id < FIRST_DISTRIBUTION)
              {
                if (auto it = copies.find(id); it != copies.end())
                {
                  for (auto part : it->second)
                  {
                    parts[part].model.record(line);
                  }
                }
              }
            });
    section(state, "\"buses\":{");
    std::vector<bool> seen(bus_part.size());
    records(state,
            '}',
            [&](const json& item, const std::string& line)
            {
              const auto& name = item.begin().key();
              const auto  id   = std::stoul(name);
              if (id >= seen.size() || seen[id] || std::to_string(id) != name || bus_part[id] == MISSING || item.begin().value().at("v").size() != net.width[id])
              {
                throw std::invalid_argument("Invalid bus state " + name);
              }
              seen[id] = true;
              parts[bus_part[id]].state.record(line);
              if (id < FIRST_DISTRIBUTION)
              {
                if (auto it = copies.find(static_cast<unsigned>(id)); it != copies.end())
                {
                  for (auto part : it->second)
                  {
                    parts[part].state.record(line);
                  }
                }
              }
            });
    for (auto& part : parts)
    {
      if (part.model.count != part.state.count)
      {
        throw std::invalid_argument("Missing bus states");
      }
      part.buses       = part.model.count;
      part.model.count = part.state.count = 0;
      part.model.append("\n],\n\"devices\":[\n");
      part.state.append("\n},\n\"devices\":{\n");
    }
    std::cout << "Bus states complete" << std::endl;

    DeviceIndex index;
    section(input, "\"devices\":[");
    records(input,
            ']',
            [&](json& device, const std::string&)
            {
              const auto id          = device.at("id").get<std::string>();
              PartId     destination = 0;
              for (const auto& [port, value] : device.at("ports").items())
              {
                if (port.starts_with("bus"))
                {
                  destination = std::max(destination, bus_part[value.get<unsigned>()]);
                }
              }
              auto& assignment = index[id];
              if (assignment.part != MISSING)
              {
                throw std::invalid_argument("Duplicate device " + id);
              }
              assignment = {destination, device.at("ports").contains("bus3")};
              if (!destination)
              {
                transmission.devices.emplace(id, std::move(device));
                return;
              }
              auto& part = parts[destination];
              if (device.contains("phases"))
              {
                for (const auto& [terminal, phases] : device.at("phases").items())
                {
                  auto&      bus    = device.at("ports").at(terminal);
                  const auto number = bus.get<unsigned>();
                  auto       order  = json::array({number});
                  for (auto& phase : phases)
                  {
                    if (phase < 1 || phase > net.width[number] || std::find(order.begin() + 1, order.end(), phase) != order.end())
                    {
                      throw std::invalid_argument("Invalid terminal phase on " + id);
                    }
                    order.push_back(phase);
                  }
                  bus = std::move(order);
                }
                device.erase("phases");
              }
              Transmission::convertRecord(device);
              part.model.record(device.dump());
            });
    std::cout << "Device assignment complete" << std::endl;
    section(state, "\"devices\":{");
    records(state,
            '}',
            [&](json& item, const std::string& line)
            {
              auto& assignment = index[item.begin().key()];
              if (assignment.part == MISSING || item.begin().value().contains("i13") != assignment.third)
              {
                throw std::invalid_argument("Invalid or repeated device state " + item.begin().key());
              }
              if (!assignment.part)
              {
                transmission.states.emplace(item.begin().key(), std::move(item.begin().value()));
              }
              else
              {
                parts[assignment.part].state.record(line);
              }
              assignment.part = MISSING;
            });
    transmission.convert();
    for (auto& [id, device] : transmission.devices)
    {
      Transmission::convertRecord(device);
      parts.front().model.record(device.dump());
      parts.front().state.record(json(id).dump() + ":" + transmission.states.at(id).dump());
    }

    json                  manifest = json::array();
    std::vector<unsigned> interfaces;
    for (const auto& [id, parts_at_bus] : copies)
    {
      interfaces.push_back(id);
    }
    for (auto& part : parts)
    {
      if (part.model.count != part.state.count)
      {
        throw std::invalid_argument("Missing device states");
      }
      part.model.append("\n]}\n");
      part.state.append("\n}}\n");
      part.model.flush();
      part.state.flush();
      part.devices = part.model.count;
      manifest.push_back({{"system_model_file", part.model.path.filename().string()},
                          {"state_file", part.state.path.filename().string()},
                          {"interface_buses", part.shared ? std::vector<unsigned>{part.shared} : interfaces},
                          {"buses", part.buses},
                          {"devices", part.devices}});
    }
    manifest.front()["rank"] = 0;
    std::ofstream out(directory / "parts.json");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << json{{"partitions", manifest}, {"buses", net.buses}, {"devices", net.devices}}.dump(1) << '\n';
    out.close();
  }
} // namespace

int main(int argc, char** argv)
{
  try
  {
    if (argc == 3 && std::string_view(argv[1]) == "--verify")
    {
      GridKit::EMT::TexasTD::verify(argv[2]);
      return 0;
    }
    if (argc >= 4 && std::string_view(argv[1]) == "--profile")
    {
      profile(argv[2], {argv + 3, static_cast<size_t>(argc - 3)});
      return 0;
    }
    if (argc != 4 || std::string_view(argv[1]).starts_with("--"))
      throw std::invalid_argument("PartitionTexasTD case.json state.json new-directory | --verify parts.json | --profile parts.json cost.rank*.json");
    split(argv[1], argv[2], argv[3]);
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
