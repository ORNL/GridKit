#include "PDAdjointTests.hpp"

int main()
{
  GridKit::Testing::TestingResults                 result;
  GridKit::Testing::PDAdjointTests<double, size_t> test;

  result += test.tgov1Step();
  result += test.scrxStep();

  return result.summary();
}
