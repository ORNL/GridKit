/**
 * @file runExciterTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT exciter tests.
 */

#include "ExciterTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::ExciterTests   test;

  result += test.sexsPti();
  result += test.ieeet1();
  result += test.esdc1a();
  result += test.exst1Pti();
  result += test.esst1a();
  result += test.esst4b();

  return result.summary();
}
