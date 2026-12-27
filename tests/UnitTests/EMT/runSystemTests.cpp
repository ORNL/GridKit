#include "SystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SystemTests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.currentBalance();
  result += test.sinusoidalSource();
  result += test.busPhases();
  result += test.terminalMapping();
  result += test.stateReplacement();
  result += test.externalVariables();
  result += test.signals();
  result += test.currentSignal();
  result += test.events();
  result += test.monitors();
  result += test.registry();
  result += test.caseFile();
  result += test.sourceAndLine();
  result += test.stateFile();

  return result.summary();
}
