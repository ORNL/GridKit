#pragma once

#include <algorithm>
#include <array>
#include <charconv>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <variant>
#include <vector>

#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace Model
  {
    template <typename scalar_type>
    class VariableMonitorController;

    namespace VariableMonitorDetail
    {
      template <typename RealT>
      void formatReal(std::string& out, RealT value)
      {
        std::array<char, 128> buffer{};
        constexpr auto        precision = std::numeric_limits<RealT>::digits10 + 1;

        auto [ptr, ec] = std::to_chars(buffer.data(),
                                       buffer.data() + buffer.size(),
                                       value,
                                       std::chars_format::scientific,
                                       precision);

        if (ec == std::errc{})
        {
          out.append(buffer.data(), ptr);
          return;
        }

        std::ostringstream os;
        os.precision(precision);
        os << std::scientific << value;
        out += os.str();
      }
    } // namespace VariableMonitorDetail

    /**
     * @enum VariableMonitorFormat
     * Available formats for monitor output
     */
    enum class VariableMonitorFormat
    {
      CSV,  ///< CSV format
      JSON, ///< JSON format
      YAML  ///< YAML format
    };

    /**
     * @enum VariableMonitorLayout
     * Available table layouts for monitor output
     */
    enum class VariableMonitorLayout
    {
      WIDE, ///< One row per sample with one column per variable
      LONG  ///< One record per sample and variable
    };

    /// Device class -> case ID (or "*") -> variable names.
    using MonitorSelection = std::map<std::string,
                                      std::map<std::string, std::vector<std::string>, std::less<>>,
                                      std::less<>>;

    /// Variables exposed by a component, bus or solver.
    class VariableMonitorBase
    {
      template <typename>
      friend class VariableMonitorController;

    public:
      /// Short alias for local use
      using Format = VariableMonitorFormat;
      /// Short alias for local use
      using Layout = VariableMonitorLayout;

      /**
       * @brief Defines information necessary to create a monitor sink
       */
      struct SinkSpec
      {
        /// Output format
        Format                               format{Format::CSV};
        /// Output file name (empty to use the borrowed stream)
        std::string                          file_name{};
        /// Delimiter (used only with CSV format currently)
        std::string                          delim{","};
        /// Table layout
        Layout                               layout{Layout::WIDE};
        /// Keep the stream alive until the monitor stops.
        std::reference_wrapper<std::ostream> stream{std::cout};
        /// Reject an output that matches no variables.
        bool                                 require_columns{false};
      };

      virtual ~VariableMonitorBase() = default;

      using GetterT = std::function<double()>;

    protected:
      VariableMonitorBase(std::string_view device_class, std::string_view id)
        : device_class_(device_class), id_(id)
      {
      }

      /// Names are in the producer's enum order.
      virtual std::span<const std::string_view> names() const                   = 0;
      virtual GetterT                           getter(std::size_t index) const = 0;

      std::string device_class_;
      std::string id_;
    };

    /// One output destination and the variables requested from its producer.
    template <typename selection_type>
    struct MonitorSpec
    {
      using SelectionT = selection_type;

      VariableMonitorBase::SinkSpec sink;
      SelectionT                    monitors{};
    };

    using ModelMonitorSpec = MonitorSpec<MonitorSelection>;

    template <typename eval_type, template <typename, typename> typename model_data_type>
    class VariableMonitor;

  } // namespace Model
} // namespace GridKit
