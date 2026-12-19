#pragma once

#include <algorithm>
#include <array>
#include <charconv>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <variant>
#include <vector>

#include <GridKit/Model/Observable.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace Model
  {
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

    /// Output destination and format for a variable recording.
    struct VariableMonitorSink
    {
      VariableMonitorFormat format;
      std::string           file_name{}; ///< Empty for stdout
      std::string           delim{","};  ///< CSV delimiter
      VariableMonitorLayout layout{VariableMonitorLayout::WIDE};
    };

    // Existing device accessors return this type.
    using VariableMonitorBase = Observable;

    template <typename eval_type, template <typename, typename> typename model_data_type>
    class VariableMonitor;

  } // namespace Model
} // namespace GridKit
