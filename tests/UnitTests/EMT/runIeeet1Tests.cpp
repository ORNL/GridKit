#include "Ieeet1Tests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Ieeet1Tests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.saturation();
  result += test.solverSettings();

  return result.summary();
}
