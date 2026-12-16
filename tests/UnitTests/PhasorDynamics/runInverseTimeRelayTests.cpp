#include "InverseTimeRelayTests.hpp"

int main()
{
  GridKit::Testing::TestingResults                        result;
  GridKit::Testing::InverseTimeRelayTests<double, size_t> test;

  result += test.configuration();
  result += test.signalInputs();

  return result.summary();
}
