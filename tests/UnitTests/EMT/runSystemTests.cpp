#include "SystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SystemTests    test;

  result += test.validation();
  result += test.terminalMapping();
  result += test.stateReplacement();
  result += test.externalVariables();
  result += test.signals();

  return result.summary();
}
