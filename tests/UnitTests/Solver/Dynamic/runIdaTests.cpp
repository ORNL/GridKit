#include "IdaTests.hpp"

int main()
{
  using namespace GridKit;
  using namespace GridKit::Testing;

  GridKit::Testing::TestingResults           result;
  GridKit::Testing::IdaTests<double, size_t> test;

  result += test.vectorKernels();
  result += test.callbackFailures();
  result += test.callback();
  result += test.delayedTurn();
  result += test.dtMonitorZero();
  result += test.dtMonitorSuppressesEpsilonFinalStep();
  result += test.fixedStep();
  result += test.suppressAlgebraicErrors();
  result += test.algebraicStateAtStop();
  result += test.restart();
  result += test.eventRestart();
  result += test.consistentICType();

  return result.summary();
}
