/**
 * @file ComponentLibrary.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT models that a case can name.
 */

#pragma once

#include <format>
#include <stdexcept>
#include <type_traits>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/Component/Switch/Switch.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#ifdef GRIDKIT_ENABLE_ENZYME
#include <GridKit/Model/EMT/Component/Converter/Regca/Regca.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/Machine.hpp>
#include <GridKit/Model/EMT/Component/Transformer/Transformer.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Park/Park.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/Pll.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/Pmu.hpp>
#endif
#include <GridKit/Model/EMT/Operators/Reference/Signal/Signal.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename ScalarT, typename IdxT>
    struct ComponentLibrary
    {
      /// Calls `visit` with each library model and its manifest
      template <typename VisitorT>
      static void forEach(VisitorT&& visit)
      {
        visit(std::type_identity<Bus<ScalarT, IdxT>>{}, BUS_MANIFEST);
        visit(std::type_identity<LineLumped<ScalarT, IdxT>>{}, LINELUMPED_MANIFEST);
        visit(std::type_identity<LoadRLC<ScalarT, IdxT>>{}, LOADRLC_MANIFEST);
        visit(std::type_identity<LoadZ<ScalarT, IdxT>>{}, LOADZ_MANIFEST);
#ifdef GRIDKIT_ENABLE_ENZYME
        visit(std::type_identity<Machine<ScalarT, IdxT>>{}, MACHINE_MANIFEST);
        visit(std::type_identity<Park<ScalarT, IdxT>>{}, PARK_MANIFEST);
        visit(std::type_identity<Pll<ScalarT, IdxT>>{}, PLL_MANIFEST);
        visit(std::type_identity<Pmu<ScalarT, IdxT>>{}, PMU_MANIFEST);
        visit(std::type_identity<Regca<ScalarT, IdxT>>{}, REGCA_MANIFEST);
        visit(std::type_identity<Transformer<ScalarT, IdxT>>{}, TRANSFORMER_MANIFEST);
#endif
        visit(std::type_identity<Signal<ScalarT, IdxT>>{}, SIGNAL_MANIFEST);
        visit(std::type_identity<Switch<ScalarT, IdxT>>{}, SWITCH_MANIFEST);
        visit(std::type_identity<VectorFit<ScalarT, IdxT>>{}, VECTORFIT_MANIFEST);
        visit(std::type_identity<VoltageSource<ScalarT, IdxT>>{}, VOLTAGESOURCE_MANIFEST);
      }

      /// Calls `visitor` with `component` as its library model
      template <typename VisitorT>
      static void visit(Component<ScalarT, IdxT>& component, VisitorT&& visitor)
      {
        bool visited = false;
        forEach(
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
