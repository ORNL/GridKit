#include <GridKit/Model/PhasorDynamics/Branch/BranchImpl.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/ReecbImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/TapController/TapControllerImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/RegcaImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1aImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Impl.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Impl.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPImpl.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceImpl.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSourceImpl.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestImpl.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouImpl.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/GensalImpl.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalImpl.hpp>

#include "ComponentState.hpp"

namespace GridKit::PhasorDynamics::steady
{
  void addDevices(System& system, const SteadyState::DataT& data, Models& models)
  {
    ComponentLibrary<>::forEach(
        [&]<class Model, class Data>(std::type_identity<Model>, std::type_identity<Data>, const auto&)
        {
          for (const auto& entry : std::get<const std::vector<Data>&>(deviceLists(data)))
          {
            if (!entry.active())
              continue;

            auto model = std::make_unique<Model>(entry);
            model->setSystemBase(data.freq_base, data.va_base);
            if constexpr (requires { model->verifyParameters(); })
            {
              const auto checks = model->verifyParameters();
              if (!checks.passed())
                throw std::invalid_argument(entry.label() + ": " + checks.errors().front());
            }
            ComponentState<Data> state(system, entry);
            model->steadyState(state);
            models.push_back(std::move(model));
          }
        });
    for (const auto& child : data.subsystems)
      addDevices(system, child, models);
  }
} // namespace GridKit::PhasorDynamics::steady
