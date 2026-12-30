#include "BlockKluTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::BlockKluTests  test;

  result += test.parts();

  return result.summary();
}
