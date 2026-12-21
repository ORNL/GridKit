#include "SystemTests.hpp"

int main()
{
  using namespace GridKit;
  using namespace GridKit::Testing;

  GridKit::Testing::TestingResults              result;
  GridKit::Testing::SystemTests<double, size_t> test;

  result += test.constructor();
  result += test.composer();
  result += test.reallocateAfterTopologyChange();
  result += test.modelVectorsAliasSystemStorage();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.linearCacheTracksChanges();
  result += test.jacobian();
  result += test.isolatedBusJacobian();
#endif

  result += test.monitorFlushesCompleteRows();
  result += test.binaryMonitorRows();
  result += test.monitoringRequiresSink();
  result += test.allocationError();
  result += test.componentInitializationError();
  result += test.signalError();

  return result.summary();
}
