#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/Gas/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace
{
  using namespace GridKit::Gas;
  using namespace GridKit::Testing;
  using SystemT = SystemModel<double, size_t>;

  TestOutcome caseFile(const SystemModelData<>& data)
  {
    SystemT    system(data);
    TestStatus success  = system.allocate() == 0;
    success            *= system.initialize() == 0;
#ifdef GRIDKIT_ENABLE_ENZYME
    SystemModel<GridKit::DependencyTracking::Variable, size_t> tracked(data);
    tracked.updateTime(0.0, 1.0);
    success *= tracked.allocate() == 0;
    success *= tracked.initialize() == 0;
    success *= tracked.evaluateResidual() == 0;
    success *= tracked.evaluateJacobian() == 0;
    system.updateTime(0.0, 1.0);
    success             *= system.evaluateJacobian() == 0;
    const auto actual    = MapFromCsr(system.getCsrJacobian());
    const auto expected  = MapFromCsr(tracked.getCsrJacobian());
    success             *= actual.size() == expected.size();
    for (size_t i = 0; i < expected.size(); ++i)
    {
      success *= isEqual(actual.at(i), expected[i], 1e-12);
    }
#endif
    const auto* p  = system.getSignalNode(1);
    success       *= p->linked() && isEqual(p->read(), 5.0);
    return success.report(__func__);
  }

  TestOutcome invalidCases(SystemModelData<> data)
  {
    TestStatus success = true;

    auto& outputs                       = data.reservoir.front().signal_outputs;
    outputs[ReservoirSignalOutputs::p]  = 1;
    success                            *= throws<std::invalid_argument>([&]()
                                             { SystemT invalid(data); });
    outputs.clear();

    data.pipe.front().nodes[PipeNodes::node1]  = "unknown";
    success                                   *= throws<std::invalid_argument>([&]()
                                             { SystemT invalid(data); });

    data.pipe.clear();
    data.junction.clear();
    success *= throws<std::invalid_argument>([&]()
                                             { SystemT invalid(data); });

    return success.report(__func__);
  }

  // One reservoir on the first arm and two at the same pressure on the other arms.
  TestOutcome simulate(SystemModelData<> data, size_t segments, bool mixer)
  {
    const double p1 = mixer ? 5.0 : 5.1;
    const double p2 = mixer ? 5.1 : 5.0;
    if (mixer)
    {
      for (auto& reservoir : data.reservoir)
      {
        reservoir.initial_values[ReservoirInitialValues::p] = reservoir.disambiguation_string == "supply" ? p1 : p2;
      }
      data.junction.front().initial_values[JunctionInitialValues::p] = p2;
    }
    if (segments == 1)
    {
      for (auto& pipe : data.pipe)
      {
        pipe.parameters.erase(PipeParameters::dxmax);
      }
    }

    SystemT    system(data);
    TestStatus success   = system.allocate() == 0;
    auto*      junction  = system.getComponent("Junction_tee");
    auto*      pipe1     = system.getComponent("Pipe_inlet");
    auto*      pipe2     = system.getComponent("Pipe_outlet1");
    auto*      pipe3     = system.getComponent("Pipe_outlet2");
    success             *= system.size() == 1 + 3 * (2 * segments - 1);

    // Check the first initialization before IDA initializes the system again.
    if (!system.hasJacobian())
    {
      success *= system.initialize() == 0;
    }
    success *= system.evaluateResidual() == 0;
    for (size_t i = 0; i < system.size(); ++i)
    {
      success *= isEqual(system.getResidual().getData()[i], 0.0, 1e-11);
    }
    success *= junction->yp().getData()[0] * (p1 - p2) > 0.0;

    {
      AnalysisManager::Sundials::Ida<double, size_t> ida(&system);
      success *= ida.configureSimulation() == 0;
      success *= ida.initializeSimulation(0.0, false) == 0;
      success *= ida.runSimulation(300.0, 1.0) == 0;
    }

    const GridKit::Model::ParameterReader parameters(data.pipe.front(), "Pipe");

    const double L      = parameters.readReal(PipeParameters::L).value();
    const double D      = parameters.readReal(PipeParameters::D).value();
    const double lambda = parameters.readReal(PipeParameters::lambda).value();
    const double a      = parameters.readReal(PipeParameters::a).value();
    const double A      = std::numbers::pi * D * D / 4;

    // Steady flow through the full pipe is independent of the segment count.
    const double p    = std::sqrt((p1 * p1 + 4 * p2 * p2) / 5);
    const double drop = p1 * p1 - p * p;
    const double m    = A * data.pressure_base / (a * data.mass_flow_base) * std::copysign(std::sqrt(D * std::abs(drop) / (lambda * L)), drop);

    success *= isEqual(system.getSignalNode(1)->read(), p, 1e-6);
    success *= isEqual(pipe1->y().getData()[pipe1->size() - 1], m, 1e-6);
    success *= isEqual(pipe2->y().getData()[segments - 1], m / 2, 1e-6);
    success *= isEqual(pipe3->y().getData()[segments - 1], m / 2, 1e-6);

#ifdef GRIDKIT_ENABLE_ENZYME
    success          *= system.allocate() == 0;
    const auto  rows  = GridKit::Testing::MapFromCsr(system.getCsrJacobian());
    const auto& row   = rows.at(junction->getResidualIndex(0));
    success          *= isEqual(row.at(pipe1->getVariableIndex(2 * segments - 2)), 1.0);
    success          *= isEqual(row.at(pipe2->getVariableIndex(segments - 1)), -1.0);
#endif

    const auto name = std::format("{} (segments = {})", mixer ? "Mixer" : "Splitter", segments);
    return success.report(name.c_str());
  }
} // namespace

int main()
{
  auto data = GridKit::Gas::parseSystemModelData("ThreePipeJunction.case.json");
  GridKit::Gas::applyState("ThreePipeJunction.state.json", data);

  GridKit::Testing::TestingResults result;
  result += caseFile(data);
  result += invalidCases(data);
  for (size_t segments : {1u, 5u})
  {
    result += simulate(data, segments, false);
    result += simulate(data, segments, true);
  }
  return result.summary();
}
