#include "WindTests.hpp"

int main(int argc, char** argv)
{
  if (argc != 2)
    return 1;
  GridKit::Testing::TestingResults result;
  GridKit::Testing::WindTests      test(argv[1]);
  result += test.equilibrium();
  result += test.frequency();
  result += test.windLimits();
  result += test.windSpeed();
  result += test.validation();
  result += test.activeCurrent();
  result += test.rideThrough();
  result += test.participation();
  result += test.derivatives();
  return result.summary();
}
