/**
 * @file StateJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Initial values of an EMT system from a state file.
 */

#pragma once

#include <algorithm>
#include <format>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/ScalarTraits.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /**
     * @brief Internal variables, inputs that the case leaves out, outputs that an input reads and submodels of `model` by enumerator name
     *
     * A number is a constant. A complex value is the phasor, at the initial time,
     * of a sinusoid of angular frequency `omega`.
     */
    template <typename ScalarT, typename IdxT, typename ModelT>
    void applyEntries(const json&                                          entries,
                      SystemModel<ScalarT, IdxT>&                          system,
                      ModelT&                                              model,
                      std::optional<typename ScalarTraits<ScalarT>::RealT> omega)
    {
      using RealT = typename ScalarTraits<ScalarT>::RealT;

      static_assert(Utilities::enum_names_distinct<typename ModelT::InputsT, typename ModelT::InternalVariablesT>(),
                    "an input cannot share its name with an internal variable");
      static_assert(Utilities::enum_names_distinct<typename ModelT::OutputsT, typename ModelT::InternalVariablesT>(),
                    "an output cannot share its name with an internal variable");
      static_assert(Utilities::enum_names_distinct<typename ModelT::InputsT, typename ModelT::OutputsT>(),
                    "an input cannot share its name with an output");

      // An object is a submodel, which may share its name with an input
      const auto input = [](const std::string& name, const json& value)
      {
        auto named = Utilities::enum_cast<typename ModelT::InputsT>(name);
        if (value.is_object())
        {
          named.reset();
        }
        return named;
      };

      for (const auto& [name, value] : entries.items())
      {
        if constexpr (requires { typename ModelT::SubmodelsT; })
        {
          if (value.is_object())
          {
            applyEntries(value, system, model.submodel(Utilities::enumKey<typename ModelT::SubmodelsT>(name, "submodel", model.id())), omega);
            continue;
          }
        }

        if (input(name, value).has_value())
        {
          continue;
        }

        auto       y      = std::span<ScalarT>{};
        auto       yp     = std::span<ScalarT>{};
        const auto output = Utilities::enum_cast<typename ModelT::OutputsT>(name);
        if (output.has_value())
        {
          y  = system.output(model, output.value());
          yp = system.outputDerivative(model, output.value());
        }
        else
        {
          const auto variable = Utilities::enumKey<typename ModelT::InternalVariablesT>(name, "variable", model.id());
          y                   = model.y(variable);
          yp                  = model.yp(variable);
        }

        if (value.size() != y.size())
        {
          throw std::invalid_argument(std::format("{}: '{}' needs {} values", model.id(), name, y.size()));
        }

        for (IdxT entry = 0; entry < y.size(); ++entry)
        {
          const json& element = value[entry];
          if (element.is_number())
          {
            y[entry]  = element.template get<RealT>();
            yp[entry] = ZERO<RealT>;
            continue;
          }

          if (!omega.has_value())
          {
            throw std::invalid_argument(std::format("{}: '{}' needs the frequency of the state", model.id(), name));
          }
          if (element.size() != 2)
          {
            throw std::invalid_argument(std::format("{}: '{}' needs numbers or complex values", model.id(), name));
          }

          const auto phasor = element.template get<Pair<RealT>>();
          y[entry]          = phasor[0];
          yp[entry]         = -omega.value() * phasor[1];
        }
      }

      // Setting an input may depend on the variables of the model
      for (const auto& [name, value] : entries.items())
      {
        const auto named = input(name, value);
        if (!named.has_value())
        {
          continue;
        }

        const auto numbers = std::ranges::all_of(value, [](const json& entry)
                                                 { return entry.is_number(); });
        if (!numbers)
        {
          throw std::invalid_argument(std::format("{}: input '{}' needs numbers", model.id(), name));
        }
        system.set(model, named.value(), value.template get<std::vector<RealT>>());
      }
    }

    /// Buses by number and devices by id; omitted values are unchanged
    template <typename ScalarT, typename IdxT>
    void applyState(const json& state, SystemModel<ScalarT, IdxT>& system)
    {
      using RealT = typename ScalarTraits<ScalarT>::RealT;

      std::optional<RealT> omega;
      if (state.contains("frequency"))
      {
        omega = TWO<RealT> * std::numbers::pi_v<RealT> * state.at("frequency").template get<RealT>();
      }

      const json buses   = state.value("buses", json::object());
      const json devices = state.value("devices", json::object());
      for (const auto& bus : buses.items())
      {
        ComponentLibrary<ScalarT, IdxT>::visit(system.bus(bus.key()), [&](auto& model)
                                               { applyEntries(bus.value(), system, model, omega); });
      }
      for (const auto& device : devices.items())
      {
        ComponentLibrary<ScalarT, IdxT>::visit(system.device(device.key()), [&](auto& model)
                                               { applyEntries(device.value(), system, model, omega); });
      }
      system.applyCommands();
    }
  } // namespace EMT
} // namespace GridKit
