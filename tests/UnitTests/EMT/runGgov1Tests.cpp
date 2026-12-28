#include "Ggov1Tests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Ggov1Tests     test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.omittedParts();
  result += test.droop();
  result += test.solverSettings();

  return result.summary();
}
