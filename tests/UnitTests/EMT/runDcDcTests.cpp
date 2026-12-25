/**
 * @file runDcDcTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT DC-DC converter tests.
 */

#include "DcDcTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::DcDcTests      test;

  result += test.residual();
  result += test.initialState();

  return result.summary();
}
