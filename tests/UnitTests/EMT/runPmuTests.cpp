#include "PmuTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::PmuTests       test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.openCurrent();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
