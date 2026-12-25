/**
 * @file runLineDistributedTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT distributed line tests.
 */

#include "LineDistributedTests.hpp"

int main()
{
  GridKit::Testing::TestingResults       result;
  GridKit::Testing::LineDistributedTests test;

  result += test.residual();
  result += test.bundled();
  result += test.delay();
  result += test.invalidData();

  return result.summary();
}
