#pragma once

#include <utility>

#include <magic_enum/magic_enum.hpp>

#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace Model
  {
    template <typename scalar_type>
    class VariableMonitorController;

    using magic_enum::enum_name;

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
      template <typename>
      friend class VariableMonitorController;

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

      VariableMonitor() = default;

      /**
       * @brief Construct monitor with component/bus class, identifier, and set
       * of variables selected for monitoring
       *
       * @param device_class Device class, such as `Genrou`
       * @param id Device identifier within its class
       * @param variables Variables selected for monitoring
       *
       * @pre id contains only ASCII letters, digits, spaces, '_', '.' and '-'.
       */
      VariableMonitor(const std::string&            device_class,
                      const std::string&            id,
                      const std::set<VariableEnum>& variables)
        : device_class_(device_class),
          id_(id)
      {
        selected_.reserve(variables.size());
        for (auto v : variables)
        {
          selected_.emplace_back(v, GetterT{});
        }
      }

      /**
       * @brief Construct from ObjData object
       *
       * @param data Expected to be derived from ComponentData
       */
      VariableMonitor(const ObjData& data)
        : VariableMonitor(data.device_class,
                          data.disambiguation_string,
                          data.monitored_variables)
      {
      }

      virtual ~VariableMonitor()
      {
      }

      bool empty() const override
      {
        return selected_.empty();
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
        for (auto& [variable, getter] : selected_)
        {
          if (variable == v)
          {
            getter = [f]
            { return static_cast<RealT>(f()); };
            return;
          }
        }
      }

    private:
      void appendEntries(std::vector<Entry>& entries) const override
      {
        for (const auto& [v, getter] : selected_)
        {
          entries.emplace_back(device_class_, id_, enum_name(v), getter);
        }
      }

      /// Keep the selection's enum order even when getters are registered out of order.
      std::vector<std::pair<VariableEnum, GetterT>> selected_;
      /// Device class, such as `Genrou`
      std::string                                   device_class_;
      /// Device identifier within its class
      std::string                                   id_;
    };
  } // namespace Model
} // namespace GridKit
