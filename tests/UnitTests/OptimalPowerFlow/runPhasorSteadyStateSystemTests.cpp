#include "PhasorSteadyStateSystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults               result;
  GridKit::Testing::PhasorSteadyStateSystemTests test;

  result += test.steadyState();
  result += test.outOfService();
  result += test.signals();
  result += test.unsupported();
  result += test.jacobian();
  result += test.hessian();
  result += test.addMachine();
  result += test.atRest();

  return result.summary();
}
