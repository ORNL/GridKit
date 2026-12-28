#include "ReecaTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::ReecaTests     test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.selections();
  result += test.withoutPoints();
  result += test.solverSettings();

  return result.summary();
}
