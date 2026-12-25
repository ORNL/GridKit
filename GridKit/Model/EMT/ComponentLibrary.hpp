/**
 * @file ComponentLibrary.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT models that a case can name.
 */

#pragma once

#include <format>
#include <stdexcept>
#include <type_traits>
#include <variant>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/Component/Switch/Switch.hpp>
#ifdef GRIDKIT_ENABLE_ENZYME
#include <GridKit/Model/EMT/Component/Converter/Regca/Regca.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/Machine.hpp>
#include <GridKit/Model/EMT/Component/Transformer/Transformer.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/Pll.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/Pmu.hpp>
#endif

namespace GridKit
{
  namespace EMT
  {
    template <typename... Models>
    struct ModelList
    {
      using ModelDataT     = std::variant<typename Models::ModelDataT...>;
      using InitialValuesT = std::variant<decltype(Models::ModelDataT::initial_values)...>;

      /// Calls `visit` with each library model and its manifest
      template <typename VisitorT>
      static void forEach(VisitorT&& visit)
      {
        (visit(std::type_identity<Models>{}, Models::MANIFEST), ...);
      }
    };

    /// Register each case model once, together with its data and state types.
    template <typename ScalarT, typename IdxT>
    struct ComponentLibrary : ModelList<Bus<ScalarT, IdxT>,
                                        LineLumped<ScalarT, IdxT>,
                                        LoadRLC<ScalarT, IdxT>,
                                        LoadZ<ScalarT, IdxT>,
#ifdef GRIDKIT_ENABLE_ENZYME
                                        Machine<ScalarT, IdxT>,
                                        Pll<ScalarT, IdxT>,
                                        Pmu<ScalarT, IdxT>,
                                        Regca<ScalarT, IdxT>,
                                        Transformer<ScalarT, IdxT>,
#endif
                                        Switch<ScalarT, IdxT>,
                                        VoltageSource<ScalarT, IdxT>>
    {
      /// Calls `visitor` with `component` as its library model
      template <typename VisitorT>
      static void visit(Component<ScalarT, IdxT>& component, VisitorT&& visitor)
      {
        bool visited = false;
        ComponentLibrary::forEach(
            [&]<typename ModelT>(std::type_identity<ModelT>, const auto&)
            {
              if (auto* model = modelCast<ModelT>(&component))
              {
                visitor(*model);
                visited = true;
              }
            });
        if (!visited)
        {
          throw std::logic_error(std::format("{}: unregistered EMT model", component.id()));
        }
      }
    };
  } // namespace EMT
} // namespace GridKit
