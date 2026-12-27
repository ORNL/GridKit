#include "SwitchTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SwitchTests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.solverSettings();
  result += test.currentZero();

  return result.summary();
}
