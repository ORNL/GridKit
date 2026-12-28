#include "Esst1aTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::Esst1aTests    test;

  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.selections();
  result += test.solverSettings();

  return result.summary();
}
