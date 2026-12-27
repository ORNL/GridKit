/**
 * @file DataReader.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Typed parameter and initial value loading from model data containers.
 */

#pragma once

#include <cmath>
#include <format>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <variant>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Model
  {
    /// Model data container with a map from each parameter to its value
    template <typename T>
    concept ParameterData =
        requires(const T& data) {
          typename T::RealT;
          typename T::IdxT;
          typename T::Parameters;
          data.parameters;
        }
        && Utilities::SizedEnum<typename T::Parameters>;

    /// A model declares its own initial values independently of its ports.
    template <typename T>
    concept InitialValueData =
        requires {
          typename T::RealT;
          typename T::IdxT;
          typename T::InitialValues;
        }
        && Utilities::SizedEnum<typename T::InitialValues>;

    /**
     * @brief Reads typed values out of one map of a model data container.
     *
     * A read method returns the provided value or std::nullopt when the
     * entry is omitted. The model chooses a default or requires a value.
     * Invalid values are rejected with std::invalid_argument naming the
     * model and entry. Real entries accept integer values and must
     * be finite.
     *
     * @tparam key_type Enumeration over the entries of the map.
     * @tparam real_type Real value type.
     * @tparam index_type Integer value type.
     * @tparam map_type Values indexed by the enumeration or by its names.
     */
    template <Utilities::SizedEnum key_type,
              typename real_type,
              typename index_type,
              typename map_type = std::map<key_type, std::variant<std::string, bool, real_type, index_type>>>
    class DataReader
    {
    private:
      using KeyT   = key_type;
      using RealT  = real_type;
      using IdxT   = index_type;
      using MapT   = map_type;
      using ValueT = typename MapT::mapped_type;

    public:
      /**
       * @param[in] values Map to read from.
       * @param[in] model Model name used in rejection messages.
       * @param[in] kind Kind of entry used in rejection messages.
       */
      DataReader(const MapT& values, std::string_view model, const char* kind)
        : values_(values),
          model_(model),
          kind_(kind)
      {
      }

      /// Read an optional real parameter or initial value.
      [[nodiscard]] std::optional<RealT> readReal(KeyT key) const
      {
        const auto* value = find(key);
        if (value == nullptr)
        {
          return std::nullopt;
        }

        RealT real{};
        if (const auto* real_value = std::get_if<RealT>(value))
        {
          real = *real_value;
        }
        else if (const auto* integer_value = std::get_if<IdxT>(value))
        {
          real = static_cast<RealT>(*integer_value);
        }
        else
        {
          reject(key, "must be numeric");
        }

        if (!std::isfinite(real))
        {
          reject(key, "must be finite");
        }

        return real;
      }

      /**
       * @brief Read an array of finite real values, accepting integers.
       * @param[in] key Parameter to look up.
       * @return The values in input order, or std::nullopt if omitted.
       * @throws std::invalid_argument for nonnumeric or nonfinite entries.
       */
      [[nodiscard]] std::optional<std::vector<RealT>> readReals(KeyT key) const
      {
        const auto* value = find(key);
        if (value == nullptr)
        {
          return std::nullopt;
        }

        std::vector<RealT> reals;
        if (const auto* real_values = std::get_if<std::vector<RealT>>(value))
        {
          reals = *real_values;
        }
        else if (const auto* integer_values = std::get_if<std::vector<IdxT>>(value))
        {
          reals.assign(integer_values->begin(), integer_values->end());
        }
        else
        {
          reject(key, "must be an array of numbers");
        }

        for (const RealT real : reals)
        {
          if (!std::isfinite(real))
          {
            reject(key, "must be finite");
          }
        }

        return reals;
      }

      /// Read an optional non-negative real value.
      [[nodiscard]] std::optional<RealT> readNonNegative(KeyT key) const
      {
        auto value = readReal(key);
        if (value && *value < ZERO<RealT>)
        {
          reject(key, "must be non-negative");
        }
        return value;
      }

      /// Read an optional boolean value.
      [[nodiscard]] std::optional<bool> readBool(KeyT key) const
      {
        return readExact<bool>(key, "must be boolean");
      }

      /// Read an optional integer value.
      [[nodiscard]] std::optional<IdxT> readInteger(KeyT key) const
      {
        return readExact<IdxT>(key, "must be an integer");
      }

      /**
       * @brief Read a value without numeric conversion.
       * @tparam entry_type Stored value or an alternative in a variant.
       * @param[in] key Entry to look up.
       * @return The stored value, or std::nullopt if omitted.
       * @throws std::invalid_argument if the stored type differs.
       */
      template <typename entry_type = ValueT>
      [[nodiscard]] std::optional<entry_type> read(KeyT key) const
      {
        return readExact<entry_type>(key, "has the wrong type");
      }

    private:
      static auto mapKey(KeyT key)
      {
        if constexpr (std::is_same_v<typename MapT::key_type, KeyT>)
        {
          return key;
        }
        else
        {
          return Utilities::enum_name(key);
        }
      }

      /// The provided value, or nullptr when the entry is omitted.
      const ValueT* find(KeyT key) const
      {
        const auto entry = values_.find(mapKey(key));
        if (entry == values_.end())
        {
          return nullptr;
        }
        return &entry->second;
      }

      /// Read an optional entry of the requested type.
      template <typename entry_type>
      [[nodiscard]] std::optional<entry_type> readExact(
          KeyT key, std::string_view reason) const
      {
        const auto* value = find(key);
        if (value == nullptr)
        {
          return std::nullopt;
        }

        if constexpr (std::is_same_v<entry_type, ValueT>)
        {
          return *value;
        }
        else
        {
          const auto* exact_value = std::get_if<entry_type>(value);
          if (!exact_value)
          {
            reject(key, reason);
          }
          return *exact_value;
        }
      }

      /// Reject the model data with a message naming the model and the entry.
      [[noreturn]] void reject(KeyT key, std::string_view reason) const
      {
        throw std::invalid_argument(
            std::format("{}: {} '{}' {}", model_, kind_, Utilities::enum_name(key), reason));
      }

      const MapT&      values_;
      std::string_view model_;
      const char*      kind_;
    };

    /**
     * @brief Reads typed parameters out of a model data container.
     *
     * @tparam ModelDataT A model data container satisfying ParameterData.
     */
    template <ParameterData ModelDataT>
    class ParameterReader
      : public DataReader<typename ModelDataT::Parameters,
                          typename ModelDataT::RealT,
                          typename ModelDataT::IdxT,
                          decltype(ModelDataT::parameters)>
    {
    public:
      /**
       * @param[in] data Model data container to read from.
       * @param[in] model Model name used in rejection messages.
       */
      ParameterReader(const ModelDataT& data, const char* model)
        : ParameterReader::DataReader(data.parameters, model, "parameter")
      {
      }
    };

    /// Initial values may be part of the model data or supplied as a named operating point.
    template <InitialValueData ModelDataT, typename MapT = decltype(ModelDataT::initial_values)>
    class InitialValueReader
      : public DataReader<typename ModelDataT::InitialValues, typename ModelDataT::RealT, typename ModelDataT::IdxT, MapT>
    {
    public:
      InitialValueReader(const ModelDataT& data, const char* model)
        : InitialValueReader::DataReader(data.initial_values, model, "initial value")
      {
      }

      /// Only the declared state fields determine which values are required.
      template <typename manifest_type>
      InitialValueReader(const MapT& values, const manifest_type& manifest)
        : InitialValueReader::DataReader(values, manifest.class_name, "initial value")
      {
        for (const auto& [name, value] : values)
        {
          if (!Utilities::enum_cast<typename ModelDataT::InitialValues>(name))
          {
            throw std::invalid_argument(
                std::format("{}: unknown initial value '{}'", manifest.class_name, name));
          }
        }
        for (const auto& entry : manifest.initial_values)
        {
          if (entry.required && !values.contains(entry.name()))
          {
            throw std::invalid_argument(
                std::format("{}: missing initial value '{}'", manifest.class_name, entry.name()));
          }
        }
      }
    };
  } // namespace Model
} // namespace GridKit
