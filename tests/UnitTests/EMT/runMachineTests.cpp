#include "MachineTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::MachineTests   test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.governor();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
