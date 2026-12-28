#include "RegcaTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::RegcaTests     test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.closedLoop();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
