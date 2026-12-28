#include "ReecbTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::ReecbTests     test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.selections();
  result += test.solverSettings();

  return result.summary();
}
