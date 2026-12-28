#include "RepcaTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::RepcaTests     test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.selections();
  result += test.integrators();
  result += test.voltageFloor();
  result += test.solverSettings();

  return result.summary();
}
