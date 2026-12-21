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
#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributed.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/Component/Switch/Switch.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>
#ifdef GRIDKIT_ENABLE_ENZYME
#include <GridKit/Model/EMT/Component/Controller/CurrentControl/CurrentControl.hpp>
#include <GridKit/Model/EMT/Component/Controller/DcLinkControl.hpp>
#include <GridKit/Model/EMT/Component/Controller/DcPowerControl.hpp>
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
#include <GridKit/Model/EMT/Component/Controller/MmcControl.hpp>
#include <GridKit/Model/EMT/Component/Controller/Mppt.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reeca.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reecb.hpp>
#include <GridKit/Model/EMT/Component/Controller/Repca.hpp>
#include <GridKit/Model/EMT/Component/Controller/SexsPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Tgov1.hpp>
#include <GridKit/Model/EMT/Component/Converter/Bridge/Bridge.hpp>
#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDc.hpp>
#include <GridKit/Model/EMT/Component/Converter/Mmc/Mmc.hpp>
#include <GridKit/Model/EMT/Component/Converter/Regca/Regca.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQ.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/Machine.hpp>
#include <GridKit/Model/EMT/Component/Source/PvArray/PvArray.hpp>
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
        visit(std::type_identity<LineDistributed<ScalarT, IdxT>>{}, LINEDISTRIBUTED_MANIFEST);
        visit(std::type_identity<LineLumped<ScalarT, IdxT>>{}, LINELUMPED_MANIFEST);
        visit(std::type_identity<LoadRLC<ScalarT, IdxT>>{}, LOADRLC_MANIFEST);
        visit(std::type_identity<LoadZ<ScalarT, IdxT>>{}, LOADZ_MANIFEST);
#ifdef GRIDKIT_ENABLE_ENZYME
        visit(std::type_identity<Bridge<ScalarT, IdxT>>{}, BRIDGE_MANIFEST);
        visit(std::type_identity<CurrentControl<ScalarT, IdxT>>{}, CURRENTCONTROL_MANIFEST);
        visit(std::type_identity<DcDc<ScalarT, IdxT>>{}, DCDC_MANIFEST);
        visit(std::type_identity<DcLinkControl<ScalarT, IdxT>>{}, DCLINKCONTROL_MANIFEST);
        visit(std::type_identity<DcPowerControl<ScalarT, IdxT>>{}, DCPOWERCONTROL_MANIFEST);
        visit(std::type_identity<Esdc1a<ScalarT, IdxT>>{}, ESDC1A_MANIFEST);
        visit(std::type_identity<Esst1a<ScalarT, IdxT>>{}, ESST1A_MANIFEST);
        visit(std::type_identity<Esst4b<ScalarT, IdxT>>{}, ESST4B_MANIFEST);
        visit(std::type_identity<Exst1Pti<ScalarT, IdxT>>{}, EXST1PTI_MANIFEST);
        visit(std::type_identity<GastPti<ScalarT, IdxT>>{}, GASTPTI_MANIFEST);
        visit(std::type_identity<Ggov1<ScalarT, IdxT>>{}, GGOV1_MANIFEST);
        visit(std::type_identity<Hygov<ScalarT, IdxT>>{}, HYGOV_MANIFEST);
        visit(std::type_identity<Ieeeg1<ScalarT, IdxT>>{}, IEEEG1_MANIFEST);
        visit(std::type_identity<Ieeest<ScalarT, IdxT>>{}, IEEEST_MANIFEST);
        visit(std::type_identity<Ieeet1<ScalarT, IdxT>>{}, IEEET1_MANIFEST);
        visit(std::type_identity<LoadPQ<ScalarT, IdxT>>{}, LOADPQ_MANIFEST);
        visit(std::type_identity<Mmc<ScalarT, IdxT>>{}, MMC_MANIFEST);
        visit(std::type_identity<MmcControl<ScalarT, IdxT>>{}, MMCCONTROL_MANIFEST);
        visit(std::type_identity<Mppt<ScalarT, IdxT>>{}, MPPT_MANIFEST);
        visit(std::type_identity<Machine<ScalarT, IdxT>>{}, MACHINE_MANIFEST);
        visit(std::type_identity<Park<ScalarT, IdxT>>{}, PARK_MANIFEST);
        visit(std::type_identity<Pll<ScalarT, IdxT>>{}, PLL_MANIFEST);
        visit(std::type_identity<Pmu<ScalarT, IdxT>>{}, PMU_MANIFEST);
        visit(std::type_identity<PvArray<ScalarT, IdxT>>{}, PVARRAY_MANIFEST);
        visit(std::type_identity<Reeca<ScalarT, IdxT>>{}, REECA_MANIFEST);
        visit(std::type_identity<Reecb<ScalarT, IdxT>>{}, REECB_MANIFEST);
        visit(std::type_identity<Regca<ScalarT, IdxT>>{}, REGCA_MANIFEST);
        visit(std::type_identity<Repca<ScalarT, IdxT>>{}, REPCA_MANIFEST);
        visit(std::type_identity<SexsPti<ScalarT, IdxT>>{}, SEXSPTI_MANIFEST);
        visit(std::type_identity<Tgov1<ScalarT, IdxT>>{}, TGOV1_MANIFEST);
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
