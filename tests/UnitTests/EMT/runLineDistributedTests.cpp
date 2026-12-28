#include "LineDistributedTests.hpp"

int main()
{
  GridKit::Testing::TestingResults       result;
  GridKit::Testing::LineDistributedTests test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.history();
  result += test.solverSettings();

  return result.summary();
}
