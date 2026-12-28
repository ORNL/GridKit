#include "MmcTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::MmcTests       test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.limits();
  result += test.equations();
  result += test.cells();
  result += test.solverSettings();

  return result.summary();
}
