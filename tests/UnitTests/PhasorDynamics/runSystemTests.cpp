#include "SystemTests.hpp"

int main()
{
  using namespace GridKit;
  using namespace GridKit::Testing;

  GridKit::Testing::TestingResults              result;
  GridKit::Testing::SystemTests<double, size_t> test;

  result += test.constructor();
  result += test.composer();
  result += test.signalBusAssembly();
  result += test.cyclicSignals();
  result += test.deviceOrder();
  result += test.sharedBusAssembly();
  result += test.componentEvaluation();
  result += test.subsystemCouplings();
  result += test.reallocateAfterTopologyChange();
  result += test.inputStorage();
  result += test.modelVectorsAliasSystemStorage();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.sparsePatternErrors();
  result += test.jacobian();
  result += test.isolatedBusJacobian();
  result += test.signalVoltageJacobian();
#endif

  result += test.allocationError();
  result += test.componentInitializationError();
  result += test.signalError();

  return result.summary();
}
