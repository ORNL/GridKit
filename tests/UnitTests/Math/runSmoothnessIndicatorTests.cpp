#include "SmoothnessIndicatorTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;

  GridKit::Testing::SmoothnessIndicatorTests<double> test;

  result += test.leadlag();
  result += test.clamp();
  result += test.deadband1();
  result += test.deadband2();
  result += test.limitIndicators();
  result += test.slew();
  result += test.linseg();
  result += test.ramp();
  result += test.saturation();
  result += test.effectiveExciterGain();
  result += test.minMax();
  result += test.antiWindupIndicator();
  result += test.antiWindup();

  return result.summary();
}
