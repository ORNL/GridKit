#include "Esdc1aTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Esdc1aTests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.selections();
  result += test.saturation();
  result += test.solverSettings();

  return result.summary();
}
