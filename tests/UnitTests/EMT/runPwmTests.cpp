#include "PwmTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::PwmTests       test;

  result += test.validation();
  result += test.pulses();
  result += test.series();
  result += test.injection();

  return result.summary();
}
