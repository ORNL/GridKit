#include "IeeestTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::IeeestTests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.orders();
  result += test.solverSettings();

  return result.summary();
}
