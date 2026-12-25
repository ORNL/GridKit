/**
 * @file runBridgeTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT bridge converter tests.
 */

#include "BridgeTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::BridgeTests    test;

  result += test.residual();
  result += test.sinusoidalState();
  result += test.invalidData();

  return result.summary();
}
