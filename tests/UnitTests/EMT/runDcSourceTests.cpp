/**
 * @file runDcSourceTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT battery and photovoltaic array tests.
 */

#include "DcSourceTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::DcSourceTests  test;

  result += test.residual();
  result += test.initialState();
  result += test.invalidData();

  return result.summary();
}
