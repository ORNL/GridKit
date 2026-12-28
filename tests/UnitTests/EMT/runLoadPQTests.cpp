#include "LoadPQTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::LoadPQTests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
