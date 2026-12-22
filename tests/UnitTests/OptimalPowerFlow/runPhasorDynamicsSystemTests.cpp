#include "PhasorDynamicsSystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults            result;
  GridKit::Testing::PhasorDynamicsSystemTests test;

  result += test.derivatives();

  return result.summary();
}
