/**
 * @file Monitor.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Monitored values of EMT components.
 */

#pragma once

#include <format>
#include <string>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    class Monitor : public Model::VariableMonitorBase
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;

    public:
      /// One column per entry of monitor `monitor` of `model`
      template <typename ModelT>
      void add(const ModelT& model, typename ModelT::MonitorableVariablesT monitor)
      {
        const auto& monitored = model.monitored(monitor);
        for (IdxT entry = 0; entry < monitored.size; ++entry)
        {
          std::string name{Utilities::enum_name(monitor)};
          if (monitored.size > 1)
          {
            name = std::format("{}[{}]", name, entry + 1);
          }
          columns_.push_back({ModelT::CLASS_NAME,
                              &model,
                              std::move(name),
                              [value = monitored.value, entry]
                              { return static_cast<double>(value(entry)); }});
        }
      }

      bool empty() const override
      {
        return columns_.empty();
      }

    protected:
      /// The values exist once the system is allocated
      void appendEntries(std::vector<Entry>& entries) const override
      {
        for (const Column& column : columns_)
        {
          entries.push_back({column.device_class, column.component->id(), column.name, column.value});
        }
      }

    private:
      struct Column
      {
        std::string_view  device_class;
        const ComponentT* component{nullptr};
        std::string       name; ///< The monitor, or `name[k]` for entry k of a vector
        GetterT           value;
      };

      std::vector<Column> columns_;
    };
  } // namespace EMT
} // namespace GridKit
