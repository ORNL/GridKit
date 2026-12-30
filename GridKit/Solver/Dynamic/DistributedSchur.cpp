/**
 * @file DistributedSchur.cpp
 * @brief Eliminate the sparse interface within rank groups, then between groups.
 */
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

#include "BlockKlu.hpp"

namespace AnalysisManager::Sundials
{
  using GridKit::Parallel::checkedIndex;

  namespace
  {
    /// Record consecutive phases only when KLU measurement was requested.
    class SchurTimer
    {
      using Stats = BlockKlu::Stats;

    public:
      explicit SchurTimer(Stats* stats)
        : stats_(stats), start_(stats ? MPI_Wtime() : 0.)
      {
      }

      void record(double Stats::* elapsed)
      {
        if (stats_)
        {
          const double now  = MPI_Wtime();
          stats_->*elapsed += now - start_;
          start_            = now;
        }
      }

    private:
      Stats* stats_;
      double start_;
    };
  } // namespace

  void BlockKlu::setExchange(SUNLinearSolver solver, GridKit::Parallel::Exchange& exchange)
  {
    auto& block    = *static_cast<BlockKlu*>(solver->content);
    block.measure_ = true;
    block.distribute(exchange.comm(), exchange.interface(), exchange.globalSize());
    block.ghosts_ = checkedIndex<sunindextype>(exchange.ghosts());
  }

  void BlockKlu::distribute(MPI_Comm comm, std::map<size_t, size_t> shared, size_t size)
  {
    for (auto [local, global] : shared)
    {
      if (local >= part_.size() || part_[local] != NONE)
      {
        throw std::invalid_argument("Shared voltage missing from the KLU border");
      }
    }
    if (shared.empty())
    {
      // Disconnected components can be eliminated entirely within this rank.
      part_ = partition({});
      build();
    }
    distributed_.emplace(comm, std::move(shared), size);
  }

  BlockKlu::DistributedSchur::DistributedSchur(MPI_Comm comm, std::map<size_t, size_t> shared, size_t size)
    : comm_(comm), shared_(std::move(shared)), size_(size)
  {
    int ranks, rank;
    MPI_Comm_size(comm, &ranks);
    MPI_Comm_rank(comm, &rank);
    // Small separators go directly to one sparse solve. Larger groups recursively
    // pass on only the variables occurring in more than one group.
    if (ranks >= 4 && size >= 32)
    {
      // Keep each node's first elimination local even for interleaved ranks.
      MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &group_);
      int largest;
      MPI_Comm_size(group_, &largest);
      MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPI_INT, MPI_MAX, comm);
      if (largest == ranks || largest == 1)
      {
        // Within a node or among node leaders, every level must shrink.
        MPI_Comm_free(&group_);
        const auto width = static_cast<int>(std::ceil(std::sqrt(ranks)));
        MPI_Comm_split(comm, rank / width, rank, &group_);
      }
      MPI_Comm_rank(group_, &rank_);
      MPI_Comm_split(comm, rank_ == 0 ? 0 : MPI_UNDEFINED, rank, &leaders_);
    }
    else
    {
      rank_ = rank;
    }
  }

  BlockKlu::DistributedSchur::~DistributedSchur()
  {
    reduced_.reset();
    if (leaders_ != MPI_COMM_NULL)
    {
      MPI_Comm_free(&leaders_);
    }
    if (group_ != MPI_COMM_NULL)
    {
      MPI_Comm_free(&group_);
    }
  }

  // A locally singular part can enlarge the border on just one rank. Its
  // additional rows are private to this group, even after a later promotion.
  void BlockKlu::DistributedSchur::build(const std::vector<sunindextype>& unknowns, const KluMatrix& local)
  {
    const auto     comm  = group();
    const uint64_t extra = unknowns.size() - shared_.size();
    uint64_t       first = 0;
    MPI_Exscan(&extra, &first, 1, MPI_UINT64_T, MPI_SUM, comm);
    first = size_ + (rank_ == 0 ? 0 : first);

    std::vector<uint64_t> ids;
    ids.reserve(unknowns.size());
    for (auto variable : unknowns)
    {
      const auto it = shared_.find(static_cast<size_t>(variable));
      ids.push_back(it == shared_.end() ? first++ : it->second);
    }
    variables_.configure(comm, ids.size());
    variables_.collect(ids, variable_, MPI_UINT64_T);
    std::vector<uint64_t> row, col, rows, cols;
    row.reserve(local.cols().size());
    col.reserve(local.cols().size());
    for (size_t i = 0; i < ids.size(); ++i)
    {
      for (auto j = local.rows()[i]; j < local.rows()[i + 1]; ++j)
      {
        row.push_back(ids[i]);
        col.push_back(ids[static_cast<size_t>(local.cols()[static_cast<size_t>(j)])]);
      }
    }
    entries_.configure(comm, row.size());
    entries_.collect(row, rows, MPI_UINT64_T);
    entries_.collect(col, cols, MPI_UINT64_T);
    dirty = false;
    if (rank_ != 0)
    {
      return;
    }

    reduced_.reset();
    // Global IDs need not be consecutive in this group. Use the same compact
    // ordering for equations, unknowns and the gathered right-hand sides.
    auto unique = variable_;
    std::ranges::sort(unique);
    unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
    const size_t size = unique.size();
    checkedIndex<sunindextype>(size);
    const auto index = [&](uint64_t id)
    { return static_cast<size_t>(std::ranges::lower_bound(unique, id) - unique.begin()); };
    for (auto& id : variable_)
    {
      id = index(id);
    }

    std::vector<size_t> order(rows.size());
    std::iota(order.begin(), order.end(), size_t{0});
    const auto position = [&](size_t i)
    { return std::pair{rows[i], cols[i]}; };
    std::ranges::sort(order, {}, position);
    std::vector<sunindextype> offsets(size + 1), columns;
    destination_.resize(order.size());
    for (size_t k = 0; k < order.size(); ++k)
    {
      const auto i = order[k];
      if (k == 0 || position(order[k - 1]) != position(i))
      {
        ++offsets[index(rows[i]) + 1];
        columns.push_back(checkedIndex<sunindextype>(index(cols[i])));
      }
      destination_[i] = columns.size() - 1;
    }
    checkedIndex<sunindextype>(columns.size());
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    solution_.resize(size);
    if (leaders_ == MPI_COMM_NULL)
    {
      matrix_.setPattern(std::move(offsets), std::move(columns));
      return;
    }

    std::vector<int> presence(size_);
    for (auto id : unique)
    {
      if (id < size_)
      {
        presence[id] = 1;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, presence.data(), checkedIndex<int>(size_), MPI_INT, MPI_SUM, leaders_);
    std::map<size_t, size_t>  shared;
    std::vector<sunindextype> border;
    size_t                    crossing = 0;
    for (size_t id = 0; id < size_; ++id)
    {
      if (presence[id] < 2)
      {
        continue;
      }
      const auto i = index(id);
      if (i < size && unique[i] == id)
      {
        shared.emplace(i, crossing);
        border.push_back(checkedIndex<sunindextype>(i));
      }
      ++crossing;
    }
    matrix_.values().resize(columns.size());
    reduced_.reset(new BlockKlu(std::move(offsets), std::move(columns), matrix_.values().data(), {}, border));
    reduced_->distribute(leaders_, std::move(shared), crossing);
  }

  bool BlockKlu::DistributedSchur::factor(const std::vector<sunindextype>& unknowns, KluMatrix& local, Stats* stats)
  {
    SchurTimer timer(stats);
    // A pattern change anywhere invalidates all maps. Numeric changes need
    // only the groups whose local contributions differ from the last factor.
    const bool changed   = !valid_ || previous_ != local.values();
    int        changes[] = {dirty, changed};
    MPI_Allreduce(MPI_IN_PLACE, changes, 2, MPI_INT, MPI_SUM, comm_);
    if (!changes[0] && !changes[1])
    {
      timer.record(&Stats::communication);
      return true;
    }

    int refresh = 1;
    if (changes[0])
      build(unknowns, local);
    else if (group_ != MPI_COMM_NULL)
    {
      int ranks;
      MPI_Comm_size(comm_, &ranks);
      if (changes[1] < ranks)
      {
        refresh = changed;
        MPI_Allreduce(MPI_IN_PLACE, &refresh, 1, MPI_INT, MPI_MAX, group_);
      }
    }
    if (refresh)
      entries_.collect(local.values(), values_, MPI_DOUBLE);
    timer.record(&Stats::communication);
    int success = 1;
    if (rank_ == 0)
    {
      if (refresh)
      {
        auto& values = matrix_.values();
        std::ranges::fill(values, 0);
        for (size_t i = 0; i < values_.size(); ++i)
          values[destination_[i]] += values_[i];
      }
      else if (stats)
        ++stats->group_reuses;

      // Even leaders with an unchanged matrix participate in the next level.
      timer.record(&Stats::assembly);
      success = reduced_ ? reduced_->factor() : (solution_.empty() || matrix_.factor());
      timer.record(&Stats::factor);
    }
    MPI_Bcast(&success, 1, MPI_INT, 0, group());
    timer.record(&Stats::communication);
    valid_ = success != 0;
    if (valid_ && changed)
    {
      previous_ = local.values();
    }
    return valid_;
  }

  bool BlockKlu::DistributedSchur::solve(std::vector<sunrealtype>& local, bool failed, Stats* stats)
  {
    SchurTimer  timer(stats);
    // The RHS gather is unconditional. No leader solves until all parts succeeded.
    int         success = !failed;
    MPI_Request request;
    MPI_Iallreduce(MPI_IN_PLACE, &success, 1, MPI_INT, MPI_MIN, comm_, &request);
    variables_.collect(local, rhs_, MPI_DOUBLE);
    MPI_Wait(&request, MPI_STATUS_IGNORE);
    timer.record(&Stats::communication);
    if (!success)
    {
      return false;
    }
    if (rank_ == 0)
    {
      std::ranges::fill(solution_, 0);
      for (size_t i = 0; i < variable_.size(); ++i)
      {
        solution_[variable_[i]] += rhs_[i];
      }
      timer.record(&Stats::assembly);
      // The first level already counted each owned RHS once. At subsequent
      // levels all remaining contributions, including shared rows, are additive.
      success = reduced_ ? reduced_->solve(solution_.data(), solution_.data()) : (solution_.empty() || matrix_.solve(solution_.data(), 1));
      timer.record(&Stats::solve);
      for (size_t i = 0; i < variable_.size(); ++i)
      {
        rhs_[i] = solution_[variable_[i]];
      }
    }
    MPI_Bcast(&success, 1, MPI_INT, 0, group());
    if (success)
    {
      variables_.scatter(rhs_, local);
    }
    timer.record(&Stats::communication);
    return success != 0;
  }
} // namespace AnalysisManager::Sundials
