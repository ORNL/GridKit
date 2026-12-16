#include <filesystem>

#include <GridKit/Model/Gas/SystemModel.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace
{
  using namespace GridKit::Gas;
  using namespace GridKit::Testing;
  using SystemT = SystemModel<double, size_t>;

  TestOutcome initialFuelDelivery(CoupledSystemModelData data)
  {
    using namespace GridKit::PhasorDynamics::Governor;
    using P = Ggov1Parameters;

    // Replace the OnePipeFast withdrawal with a governor at no load.
    data.electrical.constant_source.clear();
    data.electrical.signal                           = {{"pmech", 1}, {"m_inj", 2}, {"m_gas", 3}};
    auto& governor                                   = data.electrical.ggov1.emplace_back();
    governor.parameters                              = {{P::Rselect, size_t{0}}, {P::Wfnl, 0.2}, {P::Km, 0.5}};
    governor.signal_outputs                          = {{Ggov1SignalOutputs::pmech, 1}, {Ggov1SignalOutputs::m_inj, 2}};
    governor.signal_inputs[Ggov1SignalInputs::m_gas] = 3;

    auto& injection                                       = data.gas->injection.at(0);
    injection.signal_inputs[InjectionSignalInputs::m_inj] = 2;
    injection.signal_outputs[InjectionSignalOutputs::m]   = 3;
    injection.parameters[InjectionParameters::Preg]       = 6.5;

    SystemT    system(data);
    TestStatus success  = system.allocate() == 0;
    success            *= system.initialize() == 0;
    success            *= isEqual(system.getSignalNode(3)->read(), -0.1);
    success            *= system.evaluateResidual() == 0;
    auto* hub           = system.getComponent("TradingHub_2");
    success            *= hub->yp().getData()[0] < 0;
    success            *= isEqual(hub->getResidual().getData()[0], 0.0);

    injection.parameters[InjectionParameters::Preg] = 8.0;
    SystemT limited(data);
    success *= throws<std::invalid_argument>([&]()
                                             {
                                               limited.allocate();
                                               limited.initialize(); });
    return success.report(__func__);
  }

#ifdef GRIDKIT_ENABLE_ENZYME
  TestOutcome jacobian(const CoupledSystemModelData& data)
  {
    SystemT                                                    system(data);
    SystemModel<GridKit::DependencyTracking::Variable, size_t> tracked(data);
    system.updateTime(0.0, 1.0);
    tracked.updateTime(0.0, 1.0);
    TestStatus success   = system.allocate() == 0;
    success             *= tracked.allocate() == 0;
    success             *= tracked.initialize() == 0;
    success             *= tracked.evaluateResidual() == 0;
    success             *= tracked.evaluateJacobian() == 0;
    const auto actual    = MapFromCsr(system.getCsrJacobian());
    const auto expected  = MapFromCsr(tracked.getCsrJacobian());
    success             *= actual.size() == expected.size();
    for (size_t i = 0; i < expected.size(); ++i)
    {
      success *= isEqual(actual.at(i), expected[i], 1e-12);
    }
    return success.report(__func__);
  }
#endif
} // namespace

int main(int argc, char* argv[])
{
  if (argc != 2)
  {
    return 1;
  }
  const std::filesystem::path path = argv[1];
  auto                        data = parseCoupledSystemModelData(path.string() + ".case.json");
  applyState(path.string() + ".state.json", data);

  TestingResults result;
  if (path.filename() == "OnePipeFast")
  {
    result += initialFuelDelivery(data);
  }
#ifdef GRIDKIT_ENABLE_ENZYME
  result += jacobian(data);
#endif
  return result.summary();
}
