#include "DelayTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::DelayTests     test;

  result += test.initialInput();
  result += test.steps();
  result += test.jumps();
  result += test.turns();
  result += test.order();

  return result.summary();
}
