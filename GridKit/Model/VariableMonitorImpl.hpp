#pragma once

#include <magic_enum/magic_enum.hpp>

#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace Model
  {
    using magic_enum::enum_count;
    using magic_enum::enum_integer;

    /**
     * @brief Manage printing variables associated with a specific component or
     * bus
     */
    template <typename scalar_type,
              typename index_type,
              template <typename, typename> typename eval_type,
              template <typename, typename> typename model_data_type>
    class VariableMonitor<eval_type<scalar_type, index_type>, model_data_type>
      : public VariableMonitorBase
    {
    public:
      /// Underlying scalar value type
      using ScalarT      = scalar_type;
      /// Index type
      using IdxT         = index_type;
      /// Underlying real value type
      using RealT        = typename GridKit::ScalarTraits<ScalarT>::RealT;
      /// Type of (EvalT)Data class expected to have MonitorableVariables enum
      using ObjData      = model_data_type<RealT, IdxT>;
      /// Enum of valid monitorable variables
      using VariableEnum = typename ObjData::MonitorableVariables;

      VariableMonitor(std::string_view device_class, std::string_view id)
        : VariableMonitorBase(device_class, id)
      {
      }

      explicit VariableMonitor(const ObjData& data)
        : VariableMonitor(data.device_class, data.disambiguation_string)
      {
      }

      /**
       * @brief Associate a value getter with a variable enum value
       *
       * @note This does not designate the variable for printing. It defines how
       * to get the variable if it is printed.
       */
      template <typename FuncT>
      void set(VariableEnum v, FuncT f)
      {
        using RetT = std::remove_cvref_t<std::invoke_result_t<FuncT>>;
        static_assert(std::is_floating_point_v<RetT> || std::is_same_v<RetT, ScalarT>,
                      "Monitored variables must be real valued");
        f_[static_cast<size_t>(enum_integer(v))] = [f]
        { return static_cast<RealT>(f()); };
      }

    private:
      std::span<const std::string_view> names() const override
      {
        static constexpr auto names = magic_enum::enum_names<VariableEnum>();
        return names;
      }

      GetterT getter(std::size_t index) const override
      {
        return f_[index];
      }

      std::array<GetterT, enum_count<VariableEnum>()> f_;
    };
  } // namespace Model
} // namespace GridKit
