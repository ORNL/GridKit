#include "MeasurementPmuTests.hpp"

int main()
{
  GridKit::Testing::TestingResults      result;
  GridKit::Testing::MeasurementPmuTests test;

  result += test.configuration();
  result += test.measurement();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.jacobian();
#endif
  return result.summary();
}
