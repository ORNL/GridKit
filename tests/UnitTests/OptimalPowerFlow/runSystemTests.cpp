#include "SteadyStateTests.hpp"
#include "SystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SystemTests    test;

  result += test.allocation();
  result += test.jacobian();
  result += test.gradient();
  result += test.hessianLinearity();
  result += test.unboundedInequalities();
  result += test.configuration();
  result += test.parseCase();
  result += test.connections();
  result += test.objectiveAssembly();
  result += test.constraintAssembly();
  result += test.hessianAssembly();
  result += test.repeatedVariables();
  result += test.connectionOwnership();

  GridKit::Testing::SteadyStateTests steady_state;
  result += steady_state.currentInjection();
  result += steady_state.steadyStateDerivatives();

  return result.summary();
}
