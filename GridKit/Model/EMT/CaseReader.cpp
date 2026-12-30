/**
 * @file CaseReader.cpp
 * @brief Read an EMT case in groups and look up its state by id.
 */

#include "CaseReader.hpp"

#include <array>
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <stdexcept>

#include <GridKit/Model/EMT/SystemModelDataJSONParser.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit::EMT
{
  namespace
  {
    /// Keep one JSON value in memory. Sections are traversed directly on the stream.
    class Scanner
    {
    public:
      explicit Scanner(const std::filesystem::path& file)
        : input_(file, std::ios::binary)
      {
        if (!input_)
        {
          throw std::runtime_error("Could not open " + file.string());
        }
      }

      std::streamoff position() const
      {
        return first_ + static_cast<std::streamoff>(cursor_);
      }

      // State keys may be out of order. Adjacent lookups normally stay
      // inside this window, without a seek and a new read for each key.
      void seek(std::streamoff offset)
      {
        if (offset >= first_ && offset - first_ <= static_cast<std::streamoff>(filled_))
        {
          cursor_ = static_cast<size_t>(offset - first_);
          return;
        }
        input_.clear();
        if (!input_.seekg(offset))
          throw std::runtime_error("Cannot seek in EMT input");
        first_  = offset;
        cursor_ = filled_ = 0;
      }

      void expect(char c)
      {
        if (nextToken() != c)
          throw std::invalid_argument(std::format("Expected '{}' in EMT input", c));
        ++cursor_;
      }

      bool next(char end, bool first)
      {
        if (nextToken() == end)
        {
          ++cursor_;
          return false;
        }
        if (!first)
          expect(',');
        return true;
      }

      std::string key()
      {
        auto name = value().get<std::string>();
        expect(':');
        return name;
      }

      template <typename Visitor>
      void members(const Visitor& visit)
      {
        expect('{');
        for (bool first = true; next('}', first); first = false)
        {
          const auto offset = position();
          const auto name   = key();
          visit(name, offset);
        }
      }

      void end()
      {
        if (nextToken() != EOF)
        {
          throw std::invalid_argument("Trailing data in EMT input");
        }
      }

      json value()
      {
        return json::parse(recordText());
      }

      void skip()
      {
        (void) recordText(false);
      }

    private:
      int peek()
      {
        if (cursor_ == filled_)
        {
          if (input_.eof())
            return EOF;
          first_  = position();
          cursor_ = 0;
          input_.read(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
          if (input_.bad() || (input_.fail() && !input_.eof()))
            throw std::runtime_error("Cannot read EMT input");
          filled_ = static_cast<size_t>(input_.gcount());
          if (!filled_)
            return EOF;
        }
        return static_cast<unsigned char>(buffer_[cursor_]);
      }

      int nextToken()
      {
        int c = peek();
        while (c == ' ' || c == '\n' || c == '\r' || c == '\t')
        {
          ++cursor_;
          c = peek();
        }
        return c;
      }

      std::string recordText(bool keep = true)
      {
        std::string record;
        const auto  start = nextToken();
        if (start == '{' || start == '[' || start == '"')
        {
          size_t depth  = 0;
          bool   quoted = false;
          do
          {
            const auto c = take(record, keep);
            if (quoted && c == '\\')
            {
              take(record, keep);
            }
            else if (c == '"')
            {
              quoted = !quoted;
            }
            else if (!quoted && (c == '[' || c == '{'))
            {
              ++depth;
            }
            else if (!quoted && (c == ']' || c == '}'))
            {
              --depth;
            }
          } while (quoted || depth);
        }
        else
        {
          while (peek() != EOF && std::string_view(",]} \t\r\n").find(static_cast<char>(peek())) == std::string_view::npos)
          {
            take(record, keep);
          }
        }
        return record;
      }

      char take(std::string& record, bool keep)
      {
        if (peek() == EOF)
          throw std::invalid_argument("Incomplete EMT input");
        const char c = buffer_[cursor_++];
        if (keep)
        {
          record.push_back(c);
        }
        return c;
      }

      std::ifstream               input_;
      std::array<char, 64 * 1024> buffer_;
      std::streamoff              first_{};
      size_t                      cursor_{}, filled_{};
    };

    /// State objects may be in any order. Store offsets on disk above the in-memory limit.
    class StateIndex
    {
      struct Slot
      {
        size_t         hash{};
        std::streamoff offset{};
      };

    public:
      void allocate(size_t count)
      {
        if (count > (std::numeric_limits<long>::max() / sizeof(Slot) - 1) / 2)
        {
          throw std::overflow_error("EMT state index exceeds file offset range");
        }
        capacity_ = 2 * count + 1;
        if (capacity_ * sizeof(Slot) <= 48 * 1024 * 1024)
        {
          slots_.resize(capacity_);
        }
        else
        {
          file_.reset(std::tmpfile());
          if (!file_)
          {
            throw std::runtime_error("Cannot create temporary EMT state index");
          }
          write(capacity_ - 1, {});
        }
      }

      void insert(const std::string& id, std::streamoff offset)
      {
        const size_t hash = std::hash<std::string>{}(id);
        auto         i    = hash % capacity_;
        while (read(i).offset)
        {
          i = (i + 1) % capacity_;
        }
        write(i, {hash, offset});
      }

      json lookup(Scanner& state, const std::string& id, bool consume = true)
      {
        const size_t hash = std::hash<std::string>{}(id);
        for (size_t i = hash % capacity_;; i = (i + 1) % capacity_)
        {
          auto slot = read(i);
          if (!slot.offset)
          {
            throw std::invalid_argument("Missing state for " + id);
          }
          if (slot.hash != hash)
          {
            continue;
          }
          state.seek(std::abs(slot.offset));
          if (state.key() != id)
          {
            continue;
          }
          if (slot.offset < 0)
          {
            throw std::invalid_argument("Repeated id " + id);
          }
          if (consume)
          {
            slot.offset = -slot.offset;
            write(i, slot);
          }
          return state.value();
        }
      }

    private:
      Slot read(size_t i)
      {
        if (!file_)
        {
          return slots_[i];
        }
        Slot slot;
        if (std::fseek(file_.get(), static_cast<long>(i * sizeof(Slot)), SEEK_SET) != 0 || std::fread(&slot, sizeof(Slot), 1, file_.get()) != 1)
        {
          throw std::runtime_error("Cannot read EMT state index");
        }
        return slot;
      }

      void write(size_t i, Slot slot)
      {
        if (!file_)
        {
          slots_[i] = slot;
        }
        else if (std::fseek(file_.get(), static_cast<long>(i * sizeof(Slot)), SEEK_SET) != 0 || std::fwrite(&slot, sizeof(Slot), 1, file_.get()) != 1)
        {
          throw std::runtime_error("Cannot write EMT state index");
        }
      }

      size_t                                             capacity_{};
      std::vector<Slot>                                  slots_;
      std::unique_ptr<std::FILE, decltype(&std::fclose)> file_{nullptr, &std::fclose};
    };

    struct Section
    {
      size_t         count{};
      size_t         used{};
      std::streamoff position{};
      StateIndex     index;
    };
  } // namespace

  struct CaseReader::Input
  {
    Scanner                                              model, state;
    DataT                                                bases;
    double                                               omega{};
    Section                                              buses, devices;
    std::map<size_t, InitialValue<double>>               sources;
    std::vector<std::pair<size_t, InitialValue<double>>> readers;

    Input(const std::filesystem::path& case_file, const std::filesystem::path& state_file)
      : model(case_file), state(state_file)
    {
      bool       params     = false;
      const auto read_model = [&](const std::string& name, auto)
      {
        if (name == "buses" || name == "devices")
        {
          auto& section = name == "buses" ? buses : devices;
          if (section.position)
          {
            throw std::invalid_argument("Duplicate case section " + name);
          }
          model.expect('[');
          section.position = model.position();
          while (model.next(']', section.count == 0))
          {
            model.skip();
            ++section.count;
          }
          section.index.allocate(section.count);
        }
        else if (name == "signals")
          model.value().get_to(bases.signals);
        else if (name == "params")
        {
          const auto values = model.value();
          values.at("freq_base").get_to(bases.freq_base);
          values.at("va_base").get_to(bases.va_base);
          params = true;
        }
        else
        {
          model.skip();
        }
      };
      model.members(read_model);
      model.end();
      if (!params || !buses.position || !devices.position)
      {
        throw std::invalid_argument("Incomplete EMT case");
      }

      bool       have_buses = false, have_devices = false;
      const auto read_state = [&](const std::string& name, auto)
      {
        if (name == "buses" || name == "devices")
        {
          auto& section = name == "buses" ? buses : devices;
          auto& found   = name == "buses" ? have_buses : have_devices;
          if (found)
          {
            throw std::invalid_argument("Duplicate state section " + name);
          }
          found            = true;
          size_t     count = 0;
          const auto index = [&](const std::string& id, auto offset)
          {
            if (++count > section.count)
            {
              throw std::invalid_argument("Too many states for " + name);
            }
            section.index.insert(id, offset);
            state.skip();
          };
          state.members(index);
          if (count != section.count)
          {
            throw std::invalid_argument("Missing states for " + name);
          }
        }
        else if (name == "frequency")
        {
          omega = stateFrequency<double>(state.value());
        }
        else
        {
          state.skip();
        }
      };
      state.members(read_state);
      state.end();
      if (!have_buses || !have_devices)
      {
        throw std::invalid_argument("Incomplete EMT state");
      }
    }

    void apply(Section& section, DataT::DeviceDataT& data)
    {
      const auto& name = data.disambiguation_string;
      if (name.empty() || !Utilities::isValidIdentifier(name))
        throw std::invalid_argument(std::format("Invalid device ID '{}'", name));
      applyDeviceState(section.index.lookup(state, name), omega, data);
      for (const auto& [port, id] : data.signal_outputs)
        if (!sources.emplace(id, data.initial_values.at(port)).second)
          throw std::invalid_argument(std::format("Multiple sources for signal {}", id));
      for (const auto& [port, id] : data.signal_inputs)
        readers.emplace_back(id, data.initial_values.at(port));
    }
  };

  CaseReader::CaseReader(const std::filesystem::path& case_file, const std::filesystem::path& state_file)
    : input_(std::make_unique<Input>(case_file, state_file))
  {
  }

  CaseReader::~CaseReader() = default;

  CaseReader::DataT CaseReader::header() const
  {
    return input_->bases;
  }

  std::vector<CaseReader::DataT::BusDataT> CaseReader::selectBuses(const std::set<size_t>& ids)
  {
    auto& input   = *input_;
    auto& section = input.buses;
    if (section.used || input.devices.used)
      throw std::logic_error("Select interface buses before reading the case");

    std::vector<DataT::BusDataT> result;
    input.model.seek(section.position);
    for (size_t i = 0; i < section.count && result.size() < ids.size(); ++i)
    {
      if (i)
        input.model.expect(',');
      const auto value = input.model.value();
      const auto id    = readIndex<size_t>(value.at("number"), "bus");
      if (ids.contains(id))
      {
        auto& bus = result.emplace_back(value.get<DataT::BusDataT>());
        applyBusState(section.index.lookup(input.state, std::to_string(id), false), input.omega, bus);
      }
    }
    if (result.size() != ids.size())
      throw std::invalid_argument("Missing interface bus");
    return result;
  }

  bool CaseReader::readBuses(DataT& group)
  {
    return input_->buses.used < input_->buses.count && read(group);
  }

  bool CaseReader::read(DataT& group)
  {
    auto& input = *input_;
    group.bus.clear();
    group.device.clear();
    group.freq_base = input.bases.freq_base;
    group.va_base   = input.bases.va_base;
    auto& section   = input.buses.used < input.buses.count ? input.buses : input.devices;
    if (section.used == section.count)
    {
      for (const auto& [id, value] : input.readers)
      {
        auto it = input.sources.find(id);
        if (it == input.sources.end() || !value.matches(it->second))
        {
          throw std::invalid_argument(std::format("Initial value disagrees with source of signal {}", id));
        }
      }
      return false;
    }
    if (!section.used)
    {
      input.model.seek(section.position);
    }
    constexpr size_t GROUP_SIZE = 1024;
    const auto       end        = std::min(section.count, section.used + GROUP_SIZE);
    for (; section.used < end; ++section.used)
    {
      if (section.used)
      {
        input.model.expect(',');
      }
      const auto value = input.model.value();
      if (&section == &input.buses)
      {
        auto& bus = group.bus.emplace_back(value.get<DataT::BusDataT>());
        applyBusState(section.index.lookup(input.state, std::to_string(bus.bus_id)), input.omega, bus);
      }
      else
      {
        auto& device = group.device.emplace_back(value.get<DataT::DeviceDataT>());
        input.apply(section, device);
      }
    }
    return true;
  }
} // namespace GridKit::EMT
