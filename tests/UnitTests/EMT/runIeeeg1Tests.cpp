#include "Ieeeg1Tests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Ieeeg1Tests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.directFlow();
  result += test.solverSettings();

  return result.summary();
}
