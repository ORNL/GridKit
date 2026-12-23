#include "SteadyStateTests.hpp"

int main()
{
  GridKit::Testing::TestingResults   result;
  GridKit::Testing::SteadyStateTests test;

  result += test.quantities();
  result += test.derivatives();

  return result.summary();
}
