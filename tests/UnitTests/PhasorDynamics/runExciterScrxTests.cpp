#include "ExciterScrxTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;

  GridKit::Testing::ExciterScrxTests<double, size_t> test;

  result += test.validation();
  result += test.initialization();
  result += test.initializationDomain();
  result += test.residualEquations();
  result += test.excitationLimits();
  result += test.zeroTimeConstants();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.jacobian();
#endif

  return result.summary();
}
