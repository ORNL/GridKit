#pragma once

#include <cstddef>
#include <type_traits>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageOut/BusSignalVoltageOut.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/Reece.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCE/Repce.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/Regcb.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIP.hpp>
#include <GridKit/Model/PhasorDynamics/Measurement/PMU/Pmu.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/Ieeest.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/Aerodynamics/Aerodynamics.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGARA/Wtgara.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGPTB/Wtgptb.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGTA/Wtgta.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGTB/Wtgtb.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGTRQA/Wtgtrqa.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Enumerates component model types that have a manifest.
    template <typename scalar_type = double, typename index_type = size_t>
    struct ComponentLibrary
    {
      /// Visit each component in the library, with the context of its model type, data type, and manifest.
      template <typename visitor_type>
      static constexpr void forEach(visitor_type&& visit)
      {
        using ScalarT = scalar_type;
        using IdxT    = index_type;
        using RealT   = typename ScalarTraits<ScalarT>::RealT;

        visit(std::type_identity<Converter::Regca<ScalarT, IdxT>>{},
              std::type_identity<Converter::RegcaData<RealT, IdxT>>{},
              Converter::REGCA_MANIFEST);
        visit(std::type_identity<Converter::Regcb<ScalarT, IdxT>>{},
              std::type_identity<Converter::RegcbData<RealT, IdxT>>{},
              Converter::REGCB_MANIFEST);
        visit(std::type_identity<Controller::Reece<ScalarT, IdxT>>{},
              std::type_identity<Controller::ReeceData<RealT, IdxT>>{},
              Controller::REECE_MANIFEST);
        visit(std::type_identity<Controller::Repce<ScalarT, IdxT>>{},
              std::type_identity<Controller::RepceData<RealT, IdxT>>{},
              Controller::REPCE_MANIFEST);
        visit(std::type_identity<Wind::Aerodynamics<ScalarT, IdxT>>{},
              std::type_identity<Wind::AerodynamicsData<RealT, IdxT>>{},
              Wind::AERODYNAMICS_MANIFEST);
        visit(std::type_identity<Wind::Wtgara<ScalarT, IdxT>>{},
              std::type_identity<Wind::WtgaraData<RealT, IdxT>>{},
              Wind::WTGARA_MANIFEST);
        visit(std::type_identity<Wind::Wtgptb<ScalarT, IdxT>>{},
              std::type_identity<Wind::WtgptbData<RealT, IdxT>>{},
              Wind::WTGPTB_MANIFEST);
        visit(std::type_identity<Wind::Wtgta<ScalarT, IdxT>>{},
              std::type_identity<Wind::WtgtaData<RealT, IdxT>>{},
              Wind::WTGTA_MANIFEST);
        visit(std::type_identity<Wind::Wtgtb<ScalarT, IdxT>>{},
              std::type_identity<Wind::WtgtbData<RealT, IdxT>>{},
              Wind::WTGTB_MANIFEST);
        visit(std::type_identity<Wind::Wtgtrqa<ScalarT, IdxT>>{},
              std::type_identity<Wind::WtgtrqaData<RealT, IdxT>>{},
              Wind::WTGTRQA_MANIFEST);
        visit(std::type_identity<Branch<ScalarT, IdxT>>{},
              std::type_identity<BranchData<RealT, IdxT>>{},
              BRANCH_MANIFEST);
        visit(std::type_identity<LoadZ<ScalarT, IdxT>>{},
              std::type_identity<LoadZData<RealT, IdxT>>{},
              LOADZ_MANIFEST);
        visit(std::type_identity<LoadZIP<ScalarT, IdxT>>{},
              std::type_identity<LoadZIPData<RealT, IdxT>>{},
              LOADZIP_MANIFEST);
        visit(std::type_identity<Measurement::Pmu<ScalarT, IdxT>>{},
              std::type_identity<Measurement::PmuData<RealT, IdxT>>{},
              Measurement::PMU_MANIFEST);
        visit(std::type_identity<Genrou<ScalarT, IdxT>>{},
              std::type_identity<GenrouData<RealT, IdxT>>{},
              GENROU_MANIFEST);
        visit(std::type_identity<Gensal<ScalarT, IdxT>>{},
              std::type_identity<GensalData<RealT, IdxT>>{},
              GENSAL_MANIFEST);
        visit(std::type_identity<GenClassical<ScalarT, IdxT>>{},
              std::type_identity<GenClassicalData<RealT, IdxT>>{},
              GENCLASSICAL_MANIFEST);
        visit(std::type_identity<Controller::Reecb<ScalarT, IdxT>>{},
              std::type_identity<Controller::ReecbData<RealT, IdxT>>{},
              Controller::REECB_MANIFEST);
        visit(std::type_identity<Governor::Tgov1<ScalarT, IdxT>>{},
              std::type_identity<Governor::Tgov1Data<RealT, IdxT>>{},
              Governor::TGOV1_MANIFEST);
        visit(std::type_identity<Governor::GastPti<ScalarT, IdxT>>{},
              std::type_identity<Governor::GastPtiData<RealT, IdxT>>{},
              Governor::GASTPTI_MANIFEST);
        visit(std::type_identity<Governor::Hygov<ScalarT, IdxT>>{},
              std::type_identity<Governor::HygovData<RealT, IdxT>>{},
              Governor::HYGOV_MANIFEST);
        visit(std::type_identity<Stabilizer::Ieeest<ScalarT, IdxT>>{},
              std::type_identity<Stabilizer::IeeestData<RealT, IdxT>>{},
              Stabilizer::IEEEST_MANIFEST);
        visit(std::type_identity<Exciter::Ieeet1<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Ieeet1Data<RealT, IdxT>>{},
              Exciter::IEEET1_MANIFEST);
        visit(std::type_identity<Exciter::Esdc1a<ScalarT, IdxT>>{},
              std::type_identity<Exciter::Esdc1aData<RealT, IdxT>>{},
              Exciter::ESDC1A_MANIFEST);
        visit(std::type_identity<Exciter::SexsPti<ScalarT, IdxT>>{},
              std::type_identity<Exciter::SexsPtiData<RealT, IdxT>>{},
              Exciter::SEXSPTI_MANIFEST);
        visit(std::type_identity<Controller::Repca<ScalarT, IdxT>>{},
              std::type_identity<Controller::RepcaData<RealT, IdxT>>{},
              Controller::REPCA_MANIFEST);
        visit(std::type_identity<ConstantSignalSource<ScalarT, IdxT>>{},
              std::type_identity<ConstantSignalSourceData<RealT, IdxT>>{},
              CONSTANT_SIGNAL_SOURCE_MANIFEST);
        visit(std::type_identity<FunctionSignalSource<ScalarT, IdxT>>{},
              std::type_identity<FunctionSignalSourceData<RealT, IdxT>>{},
              FUNCTION_SIGNAL_SOURCE_MANIFEST);
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
