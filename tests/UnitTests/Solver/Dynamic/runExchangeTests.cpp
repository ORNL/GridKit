#include <GridKit/Parallel/Balance.hpp>
#include <GridKit/Parallel/Exchange.hpp>

int main(int argc, char** argv)
{
  using namespace GridKit::Parallel;
  int provided = 0;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  // Each rank supplies the other with one bus, in opposite local order.
  Exchange exchange(MPI_COMM_WORLD, {{1, rank == 0 ? 1u : 0u, 1, 0}, {2, rank == 0 ? 0u : 1u, 1, 1}});
  double   voltage = 3 + rank, rate = 7 + rank;
  exchange.beginGather(&voltage, &rate);
  exchange.finishGather();
  bool ok              = exchange.ghosts() == 1 && exchange.globalSize() == 2;
  ok                  &= exchange.y_ghost[0] == 4 - rank && exchange.yp_ghost[0] == 8 - rank;
  exchange.f_ghost[0]  = 10 + rank;
  double residual      = 1 + rank;
  exchange.sum(&residual);
  ok                  &= provided >= MPI_THREAD_FUNNELED;
  ok                  &= residual == 12;
  ok                  &= exchange.sum(&residual, rank ? -2 : 1) == -2 && residual == 12;
  ok                  &= exchange.sum(&residual, rank) == 1 && residual == 12;
  exchange.f_ghost[0]  = 20 + rank;
  ok                  &= exchange.sum(&residual, 0) == 0 && residual == 33 - rank;
  ok                  &= exchange.minimum(3 - rank) == 2;
  ok                  &= exchange.status(rank) == 1;
  ok                  &= exchange.status(rank ? -1 : 1) == -1;
  ok                  &= exchange.setRoots(static_cast<size_t>(rank)) == 1;
  double root          = rank;
  exchange.collectRoots(&root);
  ok &= root == 1 && exchange.rootsNeedGhosts();
  // Rebuild the root layout after a restart, including multiple owners.
  ok &= exchange.setRoots(1) == 2;
  double both[2]{};
  both[exchange.firstRoot()] = rank + 1;
  exchange.collectRoots(both);
  ok &= both[0] == 1 && both[1] == 2;
  ok &= exchange.setRoots(0) == 0 && !exchange.rootsNeedGhosts();
  Exchange source(MPI_COMM_WORLD, {{1, 0, 1, 0}});
  ok   &= source.setRoots(rank == 0 ? 1 : 0) == 1 && !source.rootsNeedGhosts();
  root  = rank == 0 ? 7 : 0;
  source.collectRoots(&root);
  ok &= root == 7;
  // A mismatch on one side must fail on both, with no extra collective.
  double            y[]{4.0 - rank, voltage}, yp[]{8.0 - rank, rate};
  double            f[]{1, 2}, scale[]{2, 3}, derivative[]{3, 4};
  std::vector<bool> constrained{true, false};
  exchange.initial(y, yp, f, scale, derivative, constrained);
  ok   &= f[0] == 3 && f[1] == 3 && scale[0] == 5 && derivative[1] == 7 && !constrained[0];
  y[0] += rank;
  try
  {
    exchange.initial(y, yp, f, scale, derivative, constrained);
    ok = false;
  }
  catch (const std::invalid_argument&)
  {
  }
  // A pinned, border-only part occupies its rank without charging a fictitious solve.
  ok &= balance({{0, 0, 0, 0}, {2, 3, 4}}, 2) == std::vector<int>{0, 1};
  ok &= balance({{0, 0, 0, 0}, {0, 0, 0, 1}}, 2) == std::vector<int>{0, 1};
  const std::vector<Cost> networks{{100, 100, 100, 0}, {2, 2, 2}, {4, 4, 4}};
  ok                   &= balance(networks, 2) == std::vector<int>{0, 1, 1};
  ok                   &= balance(networks, 3) == std::vector<int>{0, 2, 1};
  const auto ranks      = balance({{10, 8, 12, 1}, {5, 4, 6}, {5, 4, 6}}, 2);
  ok                   &= ranks == std::vector<int>{1, 0, 0};
  const auto placement  = balance({{2, 80, 2}, {2, 70, 2}, {2, 1, 50}, {2, 1, 51}}, 2);
  ok                   &= placement[0] != placement[1] && placement[2] != placement[3];
  try
  {
    checkedIndex<int>(std::numeric_limits<size_t>::max());
    ok = false;
  }
  catch (const std::overflow_error&)
  {
  }
  const auto failed = exchange.any(!ok);
  MPI_Finalize();
  return failed;
}
