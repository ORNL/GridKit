#include "GovernorGgov1Tests.hpp"

int main()
{
  GridKit::Testing::TestingResults     result;
  GridKit::Testing::GovernorGgov1Tests test;

  result += test.operatingPointAndControls();
  result += test.gasCoupling();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.jacobian();
#endif

  return result.summary();
}
