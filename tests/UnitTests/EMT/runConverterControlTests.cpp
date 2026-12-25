/**
 * @file runConverterControlTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT converter control tests.
 */

#include "ConverterControlTests.hpp"

int main()
{
  GridKit::Testing::TestingResults        result;
  GridKit::Testing::ConverterControlTests test;

  result += test.currentControl();
  result += test.dcLinkControl();
  result += test.dcPowerControl();
  result += test.mppt();
  result += test.mmcControl();

  return result.summary();
}
