#include "PhasorDynamicsSystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults            result;
  GridKit::Testing::PhasorDynamicsSystemTests test;

  result += test.steadyState();
  result += test.outOfService();
  result += test.unsupported();
  result += test.jacobian();
  result += test.hessian();
  result += test.atRest();

  return result.summary();
}
