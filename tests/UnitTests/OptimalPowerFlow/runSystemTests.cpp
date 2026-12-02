#include "SystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SystemTests    test;

  result += test.allocation();
  result += test.jacobian();
  result += test.gradient();
  result += test.hessianLinearity();
  result += test.startAngles();
  result += test.unboundedInequalities();
  result += test.configuration();
  result += test.signals();
  result += test.connections();
  result += test.objectiveAssembly();
  result += test.constraintAssembly();
  result += test.hessianAssembly();
  result += test.repeatedVariables();
  result += test.connectionOwnership();

  return result.summary();
}
