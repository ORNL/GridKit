#include "Exst1PtiTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Exst1PtiTests  test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
