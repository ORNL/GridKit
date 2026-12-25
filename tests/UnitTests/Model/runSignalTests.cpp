#include "SignalTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SignalTests    test;

  result += test.scalarSignals();
  result += test.vectorSignals();
  result += test.multipleReaders();
  result += test.invalidRanges();
  result += test.invalidConnections();

  return result.summary();
}
