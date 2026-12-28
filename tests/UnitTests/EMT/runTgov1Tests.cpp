#include "Tgov1Tests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Tgov1Tests     test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
