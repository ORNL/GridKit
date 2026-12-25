/**
 * @file runRenewableControlTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT renewable control tests.
 */

#include "RenewableControlTests.hpp"

int main()
{
  GridKit::Testing::TestingResults        result;
  GridKit::Testing::RenewableControlTests test;

  result += test.reecb();
  result += test.reeca();
  result += test.repca();

  return result.summary();
}
