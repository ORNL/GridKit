#include "TransformerTests.hpp"

int main()
{
  GridKit::Testing::TestingResults   result;
  GridKit::Testing::TransformerTests test;

  result += test.validation();
  result += test.caseFile();
  result += test.operatingPoint();
  result += test.windings();
  result += test.equations();
  result += test.solverSettings();

  return result.summary();
}
