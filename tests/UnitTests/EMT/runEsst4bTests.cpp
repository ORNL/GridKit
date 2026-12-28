#include "Esst4bTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Esst4bTests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.rectifier();
  result += test.solverSettings();

  return result.summary();
}
