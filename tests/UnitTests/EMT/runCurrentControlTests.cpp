#include "CurrentControlTests.hpp"

int main()
{
  GridKit::Testing::TestingResults      result;
  GridKit::Testing::CurrentControlTests test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
