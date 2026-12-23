#include "SteadyStateTests.hpp"

int main()
{
  GridKit::Testing::TestingResults   result;
  GridKit::Testing::SteadyStateTests test;

  result += test.derivatives();

  return result.summary();
}
