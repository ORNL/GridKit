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
#include <GridKit/Model/EMT/Component/Controller/Esdc1a.hpp>
#include <GridKit/Model/EMT/Component/Controller/Esst1a.hpp>
#include <GridKit/Model/EMT/Component/Controller/Esst4b.hpp>
#include <GridKit/Model/EMT/Component/Controller/Exst1Pti.hpp>
#include <GridKit/Model/EMT/Component/Controller/GastPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ggov1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Hygov.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeeg1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeest.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeet1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reeca.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reecb.hpp>
#include <GridKit/Model/EMT/Component/Controller/Repca.hpp>
#include <GridKit/Model/EMT/Component/Controller/SexsPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Tgov1.hpp>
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
                                        Esdc1a<ScalarT, IdxT>,
                                        Esst1a<ScalarT, IdxT>,
                                        Esst4b<ScalarT, IdxT>,
                                        Exst1Pti<ScalarT, IdxT>,
                                        GastPti<ScalarT, IdxT>,
                                        Ggov1<ScalarT, IdxT>,
                                        Hygov<ScalarT, IdxT>,
                                        Ieeeg1<ScalarT, IdxT>,
                                        Ieeest<ScalarT, IdxT>,
                                        Ieeet1<ScalarT, IdxT>,
                                        Machine<ScalarT, IdxT>,
                                        Pll<ScalarT, IdxT>,
                                        Pmu<ScalarT, IdxT>,
                                        Reeca<ScalarT, IdxT>,
                                        Reecb<ScalarT, IdxT>,
                                        Regca<ScalarT, IdxT>,
                                        Repca<ScalarT, IdxT>,
                                        SexsPti<ScalarT, IdxT>,
                                        Tgov1<ScalarT, IdxT>,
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
