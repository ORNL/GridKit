#include "LoadZTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::LoadZTests     test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
