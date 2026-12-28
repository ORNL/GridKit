#include "DcLinkControlTests.hpp"

int main()
{
  GridKit::Testing::TestingResults     result;
  GridKit::Testing::DcLinkControlTests test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
