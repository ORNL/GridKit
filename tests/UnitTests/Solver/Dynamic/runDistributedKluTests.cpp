#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>

#include <nvector/nvector_mpiplusx.h>

#include <GridKit/Solver/Dynamic/BlockKlu.hpp>
#include <GridKit/Solver/Dynamic/ParallelVector.hpp>

// Two pairs share different sets of 16 variables. Only variable zero crosses
// between the groups. Compare every owned value with one full KLU solve.
bool hierarchy(int rank, SUNContext context)
{
  using namespace AnalysisManager::Sundials;
  constexpr size_t            width = 16, shared = 1 + width, total = 1 + 2 * width + 10;
  const auto                  group = rank / 2;
  GridKit::Parallel::Exchange exchange(MPI_COMM_WORLD, {{1, 0, 1, 0}, {static_cast<size_t>(2 + group), 1, width, 2 * group}});
  std::vector<size_t>         global{0};
  for (size_t i = 0; i < width; ++i)
  {
    global.push_back(1 + static_cast<size_t>(group) * width + i);
  }
  const auto r = static_cast<size_t>(rank);
  for (size_t i = 0; i <= r; ++i)
  {
    global.push_back(1 + 2 * width + r * (r + 1) / 2 + i);
  }

  const auto                n = global.size();
  std::vector<sunindextype> rows{0}, cols, border;
  std::vector<double>       a;
  for (size_t i = 0; i < n; ++i)
  {
    if (i < shared)
    {
      border.push_back(static_cast<sunindextype>(i));
    }
    for (size_t j = 0; j < n; ++j)
    {
      if (i == j || i == 0 || j == 0 || (i >= shared && j == i - shared + 1) || (j >= shared && i == j - shared + 1))
      {
        cols.push_back(static_cast<sunindextype>(j));
        a.push_back(i == j ? 8.0 + rank : (i < j ? -0.25 : 0.75));
      }
    }
    rows.push_back(static_cast<sunindextype>(a.size()));
  }
  auto solver = BlockKlu::create(rows, cols, a.data(), context, {}, border);
  BlockKlu::setExchange(solver, exchange);
  BlockKlu::measure(solver);
  auto                      matrix = BlockKlu::createMatrix(context);
  std::vector<double>       b(n);
  auto                      local    = makeParallelVector(static_cast<sunindextype>(n - exchange.ghosts()), b.data() + exchange.ghosts(), context);
  auto                      x        = N_VMake_MPIPlusX(MPI_COMM_WORLD, local, context);
  auto                      separate = N_VClone(x);
  std::vector<sunindextype> pointers(total + 1), indices(total * total);
  for (size_t i = 0; i <= total; ++i)
  {
    pointers[i] = static_cast<sunindextype>(i * total);
  }
  for (size_t i = 0; i < indices.size(); ++i)
  {
    indices[i] = static_cast<sunindextype>(i % total);
  }
  KluMatrix reference;
  reference.setPattern(std::move(pointers), std::move(indices));
  bool ok = true;
  for (int step = 0; step < 7; ++step)
  {
    // Reuse, change E and F separately, change a pivot, promote, then recover.
    if (rank == 1)
    {
      if (step == 2)
      {
        a[static_cast<size_t>(rows[shared])] += 1.e-7;
      }
      if (step == 3)
      {
        // Change only F. The cached D^-1 E stays valid, but F D^-1 E changes.
        a[static_cast<size_t>(rows[2] - 1)] += 0.125;
      }
      if (step >= 4)
      {
        a.back() = step == 5 ? 0.0 : 10.0;
      }
    }
    auto& values = reference.values();
    std::ranges::fill(values, 0);
    for (size_t i = 0; i < n; ++i)
    {
      for (auto j = rows[i]; j < rows[i + 1]; ++j)
      {
        const auto k                                                     = static_cast<size_t>(j);
        values[global[i] * total + global[static_cast<size_t>(cols[k])]] = a[k];
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, values.data(), static_cast<int>(values.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    std::vector<double> expected(total);
    std::iota(expected.begin(), expected.end(), 1.0 + step);
    for (size_t i = exchange.ghosts(); i < n; ++i)
    {
      b[i] = expected[global[i]];
    }
    // Exercise both SUNDIALS contracts and preserve a distinct RHS.
    auto solution = step % 2 ? separate : x;
    if (!reference.factor() || !reference.solve(expected.data(), 1) || SUNLinSolSetup(solver, matrix) != 0 || SUNLinSolSolve(solver, matrix, solution, x, 0) != 0)
    {
      ok = false;
      break;
    }
    if (step == 1)
    {
      const auto stats  = BlockKlu::stats(solver);
      ok               &= stats.factors > 0 && stats.reused == stats.factors;
    }
    for (size_t i = exchange.ghosts(); i < n; ++i)
    {
      ok &= std::abs(N_VGetArrayPointer(solution)[i - exchange.ghosts()] - expected[global[i]]) < 1.e-11;
      if (solution != x)
        ok &= b[i] == 1.0 + step + static_cast<double>(global[i]);
    }
  }
  auto skipped = static_cast<unsigned long long>(BlockKlu::stats(solver).group_reuses);
  MPI_Allreduce(MPI_IN_PLACE, &skipped, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  ok &= skipped > 0;
  SUNLinSolFree(solver);
  SUNMatDestroy(matrix);
  N_VDestroy(separate);
  N_VDestroy(x);
  N_VDestroy(local);
  return !exchange.any(!ok);
}

int main(int argc, char** argv)
{
  using AnalysisManager::Sundials::BlockKlu;
  int level = 0;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &level);
  if (level < MPI_THREAD_FUNNELED)
  {
    MPI_Finalize();
    return 1;
  }
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  int size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  if (size == 4)
  {
    SUNContext context = nullptr;
    SUNContext_Create(MPI_COMM_WORLD, &context);
    const bool ok = hierarchy(rank, context);
    SUNContext_Free(&context);
    MPI_Finalize();
    return !ok;
  }
  GridKit::Parallel::Exchange exchange(MPI_COMM_WORLD, {{1, 0, 1, 0}});

  // Both parts contribute to the shared row. Its assembled RHS belongs to rank zero.
  SUNContext context = nullptr;
  SUNContext_Create(MPI_COMM_WORLD, &context);
  double values[] = {3, -1, -2, 2};
  auto   solver   = BlockKlu::create({0, 2, 4}, {0, 1, 0, 1}, values, context, {}, {0});
  BlockKlu::setExchange(solver, exchange);
  auto   matrix = BlockKlu::createMatrix(context);
  double rhs[2]{};
  auto   local = AnalysisManager::Sundials::makeParallelVector(2 - rank, rhs + rank, context);
  auto   x     = N_VMake_MPIPlusX(MPI_COMM_WORLD, local, context);

  bool         ok       = true;
  const double expected = rank ? -3.0 : 2.0;
  // The last change promotes the second part to the border on just one rank.
  for (double pivot : {3.0, 3.000000001, 0.0})
  {
    if (rank)
    {
      values[3] = pivot;
    }
    rhs[0] = 7;
    rhs[1] = -2 + values[3] * expected;
    if (SUNLinSolSetup(solver, matrix) != 0 || SUNLinSolSolve(solver, matrix, x, x, 0) != 0)
    {
      ok = false;
      break;
    }
    ok &= rank || std::abs(rhs[0] - 1) < 1e-13;
    ok &= std::abs(rhs[1] - expected) < 1e-13;
    if (!ok)
    {
      std::fprintf(stderr, "Rank %d at pivot %.12g got %.15g and %.15g, %zu parts\n", rank, pivot, rhs[0], rhs[1], BlockKlu::numParts(solver));
    }
  }
  // The two local lengths differ. Both WRMS norms divide by all three owned variables.
  auto weights = N_VClone(x);
  auto mask    = N_VClone(x);
  N_VConst(2, weights);
  N_VConst(1, mask);
  if (!rank)
  {
    N_VGetArrayPointer(mask)[0] = 0;
  }
  ok &= std::abs(N_VWrmsNorm(x, weights) - std::sqrt(56.0 / 3)) < 1e-13;
  ok &= std::abs(N_VWrmsNormMask(x, weights, mask) - std::sqrt(52.0 / 3)) < 1e-13;
  N_VDestroy(mask);
  N_VDestroy(weights);

  // With both pivots zero the full system is singular. Both ranks must fail.
  values[3] = 0;
  if (SUNLinSolSetup(solver, matrix) == 0)
  {
    std::fprintf(stderr, "Rank %d accepted the singular matrix\n", rank);
    ok = false;
  }
  SUNLinSolFree(solver);
  SUNMatDestroy(matrix);
  N_VDestroy(x);
  N_VDestroy(local);
  SUNContext_Free(&context);
  const auto failed = exchange.any(!ok);
  MPI_Finalize();
  return failed;
}
