#include "VectorFitTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::VectorFitTests test;

  result += test.validation();
  result += test.equations();
  result += test.initialization();
  result += test.absoluteTolerances();

  return result.summary();
}
