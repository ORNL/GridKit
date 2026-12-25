#include "GovernorHygovTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;

  GridKit::Testing::GovernorHygovTests<double, size_t> test;

  result += test.component();
  result += test.validation();
  result += test.operatingPoint();
  result += test.equations();
  result += test.limits();
  result += test.gateCurve();
  result += test.monitors();

  return result.summary();
}
