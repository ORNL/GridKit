#include "DefiniteTimeRelayTests.hpp"

int main()
{
  GridKit::Testing::TestingResults                         result;
  GridKit::Testing::DefiniteTimeRelayTests<double, size_t> test;

  result += test.configuration();
  result += test.pickupAndReset();
  result += test.branchCurrent();
  return result.summary();
}
