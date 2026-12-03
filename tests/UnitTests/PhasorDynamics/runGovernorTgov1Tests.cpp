#include "GovernorTgov1Tests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;

  GridKit::Testing::GovernorTgov1Tests<double, size_t> test;

  result += test.constructor();
  result += test.accessors();
  result += test.residual();
  result += test.zeroInitialResidual();
  result += test.standaloneFromPmech();
  result += test.standaloneFromPref();
  result += test.nonzeroSpeedDeviation();
  result += test.componentAndSystemBases();
  result += test.valveLimitViolations();
  result += test.invalidInitialValues();
  result += test.inconsistentInitialValues();
  result += test.connectedReferenceSignal();
  result += test.generatorCoupledInitialization();
  result += test.initializationOrder();
  result += test.stateFileInitialization();
  result += test.repeatedInitialization();
  result += test.nonfiniteConnectedSignals();
  result += test.floatingPointOverflow();
  result += test.reversedOrderConflict();
  result += test.prefSignalOnSystemBase();
  result += test.generatorCoupledSystemBase();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.jacobian();
#endif

  return result.summary();
}
