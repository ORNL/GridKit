#include "GastPtiTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::GastPtiTests   test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.fixedValve();
  result += test.solverSettings();

  return result.summary();
}
