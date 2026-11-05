/**
 * @file ComponentLibrary.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT models that a case can name.
 */

#pragma once

#include <format>
#include <stdexcept>
#include <type_traits>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/Pll.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/Pmu.hpp>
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
        visit(std::type_identity<LoadZ<ScalarT, IdxT>>{}, LOADZ_MANIFEST);
        visit(std::type_identity<Pll<ScalarT, IdxT>>{});
        visit(std::type_identity<Pmu<ScalarT, IdxT>>{});
        visit(std::type_identity<Signal<ScalarT, IdxT>>{}, SIGNAL_MANIFEST);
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
