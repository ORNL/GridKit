/**
 * @file BlockKlu.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Parallel factorization of a sparse matrix by the subtrees of its elimination tree.
 */

#include "BlockKlu.hpp"

#include <klu.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <new>
#include <numeric>
#include <stdexcept>
#include <utility>

#include <sundials/sundials_errors.h>
#include <sundials/sundials_nvector.h>

#include <GridKit/Utilities/Parallel.hpp>

namespace AnalysisManager
{
  namespace Sundials
  {
    namespace
    {
      // SUNDIALS names the KLU routines of its index type, except these
#if defined(SUNDIALS_INT64_T)
      constexpr auto kluGrowth         = klu_l_rgrowth;
      constexpr auto kluSolveTranspose = klu_l_tsolve;
      constexpr auto amdOrder          = amd_l_order;
#else
      constexpr auto kluGrowth         = klu_rgrowth;
      constexpr auto kluSolveTranspose = klu_tsolve;
      constexpr auto amdOrder          = amd_order;
#endif

      /// KLU ordering by approximate minimum degree
      constexpr int KLU_ORDERING_AMD = 0;

      using GridKit::Utilities::parallelFor;
      using Size = std::size_t;
    } // namespace

    KluMatrix::~KluMatrix()
    {
      clear();
    }

    void KluMatrix::clear()
    {
      if (numeric_ != nullptr)
      {
        sun_klu_free_numeric(&numeric_, &common_);
      }
      if (symbolic_ != nullptr)
      {
        sun_klu_free_symbolic(&symbolic_, &common_);
      }
    }

    void KluMatrix::setPattern(std::vector<sunindextype> rows, std::vector<sunindextype> cols)
    {
      clear();
      rows_ = std::move(rows);
      cols_ = std::move(cols);
      values_.assign(cols_.size(), 0);
      sun_klu_defaults(&common_);
      common_.ordering = KLU_ORDERING_AMD;
    }

    /**
     * @brief Factor the matrix, with the pivots of the last factorization while they stay accurate.
     *
     * Equations in different units make every matrix look ill-conditioned, and
     * new pivots do not help. The pivot growth measures the accuracy that the
     * kept pivots lose.
     *
     * @return False if the matrix is singular.
     */
    bool KluMatrix::factor()
    {
      static const sunrealtype MIN_RCOND  = std::pow(std::numeric_limits<sunrealtype>::epsilon(), 2.0 / 3.0); // That of SUNDIALS
      static const sunrealtype MIN_GROWTH = std::sqrt(std::numeric_limits<sunrealtype>::epsilon());

      auto* rows   = rows_.data();
      auto* cols   = cols_.data();
      auto* values = values_.data();
      if (numeric_ != nullptr)
      {
        // A zero pivot in a singleton block can have unit growth. It still needs new pivots.
        bool accurate = sun_klu_refactor(rows, cols, values, symbolic_, numeric_, &common_) && common_.status == KLU_OK && sun_klu_rcond(symbolic_, numeric_, &common_) && common_.rcond > 0;
        if (accurate && !(common_.rcond >= MIN_RCOND))
        {
          accurate = kluGrowth(rows, cols, values, symbolic_, numeric_, &common_) && common_.rgrowth >= MIN_GROWTH;
        }
        if (accurate)
        {
          return true;
        }
        sun_klu_free_numeric(&numeric_, &common_);
      }

      if (!symbolic_)
      {
        symbolic_ = sun_klu_analyze(size(), rows, cols, &common_);
        if (!symbolic_)
        {
          return false;
        }
      }
      numeric_ = sun_klu_factor(rows, cols, values, symbolic_, &common_);
      return numeric_ != nullptr && common_.status == KLU_OK;
    }

    /// Replace the `count` right-hand sides at `b` by their solutions. The rows of the matrix are the columns that KLU factors.
    bool KluMatrix::solve(sunrealtype* b, sunindextype count)
    {
      return kluSolveTranspose(symbolic_, numeric_, size(), count, b, &common_) != 0;
    }

    SUNMatrix BlockKlu::createMatrix(SUNContext context)
    {
      SUNMatrix matrix = SUNMatNewEmpty(context);
      if (matrix != nullptr)
      {
        matrix->ops->getid = [](SUNMatrix)
        { return SUNMATRIX_CUSTOM; };
        // The pattern is constant and the model writes every value, so IDA has nothing to clear
        matrix->ops->zero = [](SUNMatrix) -> SUNErrCode
        { return SUN_SUCCESS; };
      }
      return matrix;
    }

    SUNLinearSolver BlockKlu::create(
        std::vector<sunindextype> rows, std::vector<sunindextype> cols, const sunrealtype* values, SUNContext context, PartLimits limits, std::vector<sunindextype> interface)
    {
      if (rows.size() < 2)
      {
        throw std::invalid_argument("Empty BlockKlu matrix");
      }
      std::unique_ptr<BlockKlu> block(new BlockKlu(std::move(rows), std::move(cols), values, limits, interface));
      SUNLinearSolver           solver = SUNLinSolNewEmpty(context);
      if (solver == nullptr)
      {
        return nullptr;
      }
      solver->content      = block.release();
      solver->ops->gettype = [](SUNLinearSolver)
      { return SUNLINEARSOLVER_DIRECT; };
      solver->ops->getid = [](SUNLinearSolver)
      { return SUNLINEARSOLVER_CUSTOM; };
      solver->ops->setup = [](SUNLinearSolver self, SUNMatrix) -> int
      {
        if (!static_cast<BlockKlu*>(self->content)->factor())
        {
          return SUNLS_LUFACT_FAIL;
        }
        return SUN_SUCCESS;
      };
      solver->ops->solve = [](SUNLinearSolver self, SUNMatrix, N_Vector x, N_Vector b, sunrealtype) -> int
      {
        if (!static_cast<BlockKlu*>(self->content)->solve(N_VGetArrayPointer(b), N_VGetArrayPointer(x)))
        {
          return SUNLS_PACKAGE_FAIL_REC;
        }
        return SUN_SUCCESS;
      };
      solver->ops->free = [](SUNLinearSolver self) -> SUNErrCode
      {
        delete static_cast<BlockKlu*>(self->content);
        self->content = nullptr;
        SUNLinSolFreeEmpty(self);
        return SUN_SUCCESS;
      };
      return solver;
    }

    void BlockKlu::measure(SUNLinearSolver solver)
    {
      auto& block          = *static_cast<BlockKlu*>(solver->content);
      block.measure_       = true;
      block.measure_parts_ = true;
    }

    std::vector<BlockKlu::Cost> BlockKlu::costs(SUNLinearSolver solver)
    {
      std::vector<Cost> costs;
      for (const auto& part : static_cast<BlockKlu*>(solver->content)->parts_)
      {
        costs.push_back({part.unknowns.front(), part.matrix.fill(), part.matrix.peakBytes(), part.solve_seconds});
      }
      return costs;
    }

    BlockKlu::Stats BlockKlu::stats(SUNLinearSolver solver)
    {
      return static_cast<const BlockKlu*>(solver->content)->stats_;
    }

    std::size_t BlockKlu::numParts(SUNLinearSolver solver)
    {
      return static_cast<const BlockKlu*>(solver->content)->parts_.size();
    }

    BlockKlu::BlockKlu(std::vector<sunindextype> rows, std::vector<sunindextype> cols, const sunrealtype* values, PartLimits limits, const std::vector<sunindextype>& interface)
      : rows_(std::move(rows)), cols_(std::move(cols)), values_(values), limits_(limits)
    {
      if (rows_.empty() || rows_.front() != 0 || !std::ranges::is_sorted(rows_) || !std::in_range<sunindextype>(rows_.size() - 1) || !std::in_range<sunindextype>(cols_.size())
          || rows_.back() != static_cast<sunindextype>(cols_.size()) || std::ranges::any_of(cols_, [&](auto col)
                                                                                            { return col < 0 || static_cast<Size>(col) >= rows_.size() - 1; }))
      {
        throw std::invalid_argument("Invalid BlockKlu CSR pattern");
      }
      part_ = interface.empty() ? partition() : partition(interface);
      build();
    }

    /// Removing the named bus voltages separates the physical feeders.
    std::vector<sunindextype> BlockKlu::partition(const std::vector<sunindextype>& interface) const
    {
      const Size                n = rows_.size() - 1;
      std::vector<sunindextype> parent(n);
      std::iota(parent.begin(), parent.end(), 0);
      for (auto index : interface)
      {
        if (index < 0 || static_cast<Size>(index) >= n)
        {
          throw std::invalid_argument("Invalid interface variable");
        }
        parent[static_cast<Size>(index)] = NONE;
      }
      const auto root = [&](Size i)
      {
        while (static_cast<Size>(parent[i]) != i)
        {
          parent[i] = parent[static_cast<Size>(parent[i])];
          i         = static_cast<Size>(parent[i]);
        }
        return i;
      };
      for (Size i = 0; i < n; ++i)
      {
        if (parent[i] == NONE)
        {
          continue;
        }
        for (auto j = rows_[i]; j < rows_[i + 1]; ++j)
        {
          const auto col = static_cast<Size>(cols_[static_cast<Size>(j)]);
          if (parent[col] != NONE)
          {
            parent[root(col)] = static_cast<sunindextype>(root(i));
          }
        }
      }
      std::vector<sunindextype> labels(n, NONE), parts(n, NONE);
      sunindextype              count = 0;
      for (Size i = 0; i < n; ++i)
      {
        if (parent[i] == NONE)
        {
          continue;
        }
        auto& label = labels[root(i)];
        if (label == NONE)
        {
          label = count++;
        }
        parts[i] = label;
      }
      return parts;
    }

    /**
     * @brief Part of each unknown, or NONE in the border.
     *
     * @throws std::bad_alloc if the ordering fails.
     */
    std::vector<sunindextype> BlockKlu::partition() const
    {
      const auto                size = static_cast<sunindextype>(rows_.size() - 1);
      std::vector<sunindextype> part(static_cast<Size>(size), NONE);
      if (size < limits_.size)
      {
        return part;
      }

      std::vector<sunindextype> order(part.size());
      if (amdOrder(size, rows_.data(), cols_.data(), order.data(), nullptr, nullptr) < AMD_OK)
      {
        throw std::bad_alloc{};
      }
      std::vector<sunindextype> position(part.size());
      for (Size k = 0; k < order.size(); ++k)
      {
        position[static_cast<Size>(order[k])] = static_cast<sunindextype>(k);
      }

      // Neighbors of each position that come before it
      const auto forEachEntry = [&](const auto& visit)
      {
        for (Size row = 0; row < part.size(); ++row)
        {
          for (auto entry = rows_[row]; entry < rows_[row + 1]; ++entry)
          {
            const auto [before, after] = std::minmax({position[row], position[static_cast<Size>(cols_[static_cast<Size>(entry)])]});
            if (before != after)
            {
              visit(static_cast<Size>(before), static_cast<Size>(after));
            }
          }
        }
      };
      std::vector<Size> first(part.size() + 1, 0);
      forEachEntry([&](Size, Size after)
                   { ++first[after + 1]; });
      std::partial_sum(first.begin(), first.end(), first.begin());
      std::vector<sunindextype> earlier(first.back());
      std::vector<Size>         next(first.begin(), first.end() - 1);
      forEachEntry(
          [&](Size before, Size after)
          {
            earlier[next[after]] = static_cast<sunindextype>(before);
            ++next[after];
          });
      std::vector<Size>().swap(next);

      // Elimination tree of the symmetric pattern
      std::vector<sunindextype> parent(part.size(), NONE);
      std::vector<sunindextype> ancestor(part.size(), NONE);
      for (sunindextype k = 0; k < size; ++k)
      {
        for (Size entry = first[static_cast<Size>(k)]; entry < first[static_cast<Size>(k) + 1]; ++entry)
        {
          sunindextype node = earlier[entry];
          while (node != NONE && node < k)
          {
            const auto         at    = static_cast<Size>(node);
            const sunindextype above = ancestor[at];
            ancestor[at]             = k;
            if (above == NONE)
            {
              parent[at] = k;
            }
            node = above;
          }
        }
      }

      // Unknowns in the subtree of each node, and later unknowns that the subtree touches
      std::vector<sunindextype>  weight(part.size(), 1);
      std::vector<sunindextype>  interface(part.size(), 0);
      std::vector<sunindextype>& mark = ancestor;
      std::ranges::fill(mark, NONE);
      for (sunindextype k = 0; k < size; ++k)
      {
        const auto at = static_cast<Size>(k);
        mark[at]      = k;
        for (Size entry = first[at]; entry < first[at + 1]; ++entry)
        {
          for (sunindextype node = earlier[entry]; mark[static_cast<Size>(node)] != k; node = parent[static_cast<Size>(node)])
          {
            mark[static_cast<Size>(node)] = k;
            ++interface[static_cast<Size>(node)];
          }
        }
        if (parent[at] != NONE)
        {
          weight[static_cast<Size>(parent[at])] += weight[at];
        }
      }

      // The largest subtrees within the limits, from the roots down
      sunindextype parts = 0;
      for (sunindextype k = size - 1; k >= 0; --k)
      {
        const auto at    = static_cast<Size>(k);
        auto&      label = part[static_cast<Size>(order[at])];
        if (parent[at] != NONE)
        {
          label = part[static_cast<Size>(order[static_cast<Size>(parent[at])])];
        }
        if (label == NONE && weight[at] >= limits_.smallest && weight[at] <= limits_.size && interface[at] <= limits_.interface)
        {
          label = parts;
          ++parts;
        }
      }
      return part;
    }

    /// Set the matrices of the parts and of the border from the part of each unknown
    void BlockKlu::build()
    {
      const auto count = part_.empty() ? 0 : static_cast<Size>(*std::ranges::max_element(part_) + 1);

      local_.assign(part_.size(), 0);
      border_unknowns_.clear();
      std::vector<Part>().swap(parts_);
      parts_ = std::vector<Part>(count);
      for (Size unknown = 0; unknown < part_.size(); ++unknown)
      {
        auto* unknowns = &border_unknowns_;
        if (part_[unknown] != NONE)
        {
          unknowns = &parts_[static_cast<Size>(part_[unknown])].unknowns;
        }
        local_[unknown] = static_cast<sunindextype>(unknowns->size());
        unknowns->push_back(static_cast<sunindextype>(unknown));
      }

      // Rows of the parts
      parallelFor(count,
                  1,
                  [&](Size k)
                  {
                    Part&                     part = parts_[k];
                    std::vector<sunindextype> rows{0};
                    std::vector<sunindextype> cols;
                    for (const sunindextype unknown : part.unknowns)
                    {
                      const auto row = static_cast<Size>(unknown);
                      for (auto entry = rows_[row]; entry < rows_[row + 1]; ++entry)
                      {
                        const auto col = static_cast<Size>(cols_[static_cast<Size>(entry)]);
                        if (part_[col] == NONE)
                        {
                          part.from_border.push_back({local_[row], local_[col], entry, 0});
                        }
                        else
                        {
                          cols.push_back(local_[col]);
                          part.source.push_back(entry);
                        }
                      }
                      rows.push_back(static_cast<sunindextype>(cols.size()));
                    }
                    part.matrix.setPattern(std::move(rows), std::move(cols));
                    part.solution.resize(part.unknowns.size());
                  });

      // Rows of the border
      for (const sunindextype unknown : border_unknowns_)
      {
        const auto row = static_cast<Size>(unknown);
        for (auto entry = rows_[row]; entry < rows_[row + 1]; ++entry)
        {
          const auto col = static_cast<Size>(cols_[static_cast<Size>(entry)]);
          if (part_[col] != NONE)
          {
            parts_[static_cast<Size>(part_[col])].to_border.push_back({local_[row], local_[col], entry, 0});
          }
        }
      }

      // Number the border unknowns of each part
      const auto number = [](std::vector<Coupling>& entries, sunindextype Coupling::* index)
      {
        std::vector<sunindextype> unknowns;
        for (const Coupling& entry : entries)
        {
          unknowns.push_back(entry.*index);
        }
        std::ranges::sort(unknowns);
        const auto repeated = std::ranges::unique(unknowns);
        unknowns.erase(repeated.begin(), repeated.end());
        for (Coupling& entry : entries)
        {
          entry.*index = static_cast<sunindextype>(std::ranges::lower_bound(unknowns, entry.*index) - unknowns.begin());
        }
        return unknowns;
      };
      for (Part& part : parts_)
      {
        part.border_rows = number(part.to_border, &Coupling::row);
        part.border_cols = number(part.from_border, &Coupling::col);
        // Keep a transmission backbone with many terminals in the sparse border.
        part.singular    = part.border_cols.size() > static_cast<Size>(limits_.interface);
      }
      if (joinSingularParts())
      {
        return;
      }
      buildBorder();

      // No thread should end with a large part
      batches_.clear();
      part_order_.resize(count);
      std::iota(part_order_.begin(), part_order_.end(), Size{0});
      std::ranges::stable_sort(part_order_, std::ranges::greater{}, [this](Size k)
                               { return parts_[k].unknowns.size(); });
    }

    /// Set the pattern of the border: its own entries, then those that the parts add
    void BlockKlu::buildBorder()
    {
      struct Entry
      {
        sunindextype row;
        sunindextype col;
        sunindextype source;
      };

      std::vector<Entry> entries;
      for (Size row = 0; row < border_unknowns_.size(); ++row)
      {
        const auto unknown = static_cast<Size>(border_unknowns_[row]);
        for (auto entry = rows_[unknown]; entry < rows_[unknown + 1]; ++entry)
        {
          const auto col = static_cast<Size>(cols_[static_cast<Size>(entry)]);
          if (part_[col] == NONE)
          {
            entries.push_back({static_cast<sunindextype>(row), local_[col], entry});
          }
        }
      }
      for (const Part& part : parts_)
      {
        for (const sunindextype col : part.border_cols)
        {
          for (const sunindextype row : part.border_rows)
          {
            entries.push_back({row, col, NONE});
          }
        }
      }

      // An entry of the border itself comes before the others at its place
      const auto place = [](const Entry& entry)
      { return std::pair{entry.row, entry.col}; };
      std::ranges::stable_sort(entries, {}, place);
      const auto repeated = std::ranges::unique(entries, {}, place);
      entries.erase(repeated.begin(), repeated.end());

      if (!std::in_range<sunindextype>(entries.size()))
      {
        throw std::overflow_error("Schur nonzero count exceeds KLU index range");
      }
      std::vector<sunindextype> rows(border_unknowns_.size() + 1, 0);
      std::vector<sunindextype> cols;
      border_source_.clear();
      for (const Entry& entry : entries)
      {
        ++rows[static_cast<Size>(entry.row) + 1];
        cols.push_back(entry.col);
        border_source_.push_back(entry.source);
      }
      std::partial_sum(rows.begin(), rows.end(), rows.begin());

      for (Part& part : parts_)
      {
        part.schur_entry.clear();
        for (const sunindextype col : part.border_cols)
        {
          for (const sunindextype row : part.border_rows)
          {
            const auto found = std::ranges::lower_bound(entries, std::pair{row, col}, {}, place);
            part.schur_entry.push_back(static_cast<sunindextype>(found - entries.begin()));
          }
        }
        part.schur.resize(part.schur_entry.size());
        part.influence.resize(part.unknowns.size() * part.border_cols.size());
      }
      border_.setPattern(std::move(rows), std::move(cols));
      border_solution_.resize(border_unknowns_.size());
#ifdef GRIDKIT_ENABLE_MPI
      if (distributed_)
      {
        distributed_->dirty = true;
      }
#endif
    }

    /// Reuse D, its influence D^-1 E and the Schur contribution F D^-1 E
    /// independently. Only exact coefficient equality permits reuse.
    bool BlockKlu::eliminate(Part& part) const
    {
      auto& values   = part.matrix.values();
      bool  refactor = !part.matrix.factored();
      for (Size k = 0; !refactor && k < values.size(); ++k)
      {
        refactor = values[k] != values_[part.source[k]];
      }
      part.refactored = refactor;
      if (refactor)
      {
        for (Size k = 0; k < values.size(); ++k)
        {
          values[k] = values_[part.source[k]];
        }
        if (!part.matrix.factor())
        {
          return false;
        }
      }

      const auto update = [this](std::vector<Coupling>& entries)
      {
        bool changed = false;
        for (auto& entry : entries)
        {
          const auto value = values_[entry.source];
          if (entry.value != value)
          {
            entry.value = value;
            changed     = true;
          }
        }
        return changed;
      };
      const bool from = update(part.from_border);
      const bool to   = update(part.to_border);
      if (!refactor && !from && !to)
      {
        return true;
      }

      const Size size  = part.unknowns.size();
      const Size width = part.border_cols.size();
      const Size rows  = part.border_rows.size();
      if (refactor || from)
      {
        std::ranges::fill(part.influence, 0);
        for (const Coupling& entry : part.from_border)
        {
          part.influence[static_cast<Size>(entry.col) * size + static_cast<Size>(entry.row)] = entry.value;
        }
        if (width > 0 && !part.matrix.solve(part.influence.data(), static_cast<sunindextype>(width)))
        {
          return false;
        }
      }

      std::ranges::fill(part.schur, 0);
      for (Size col = 0; col < width; ++col)
      {
        const sunrealtype* influence = part.influence.data() + col * size;
        for (const Coupling& entry : part.to_border)
        {
          part.schur[col * rows + static_cast<Size>(entry.row)] += entry.value * influence[entry.col];
        }
      }
      return true;
    }

    /// Move the parts that are singular by themselves to the border, and return whether there are any
    bool BlockKlu::joinSingularParts()
    {
      if (std::ranges::none_of(parts_, &Part::singular))
      {
        return false;
      }
      std::vector<sunindextype> label(parts_.size(), NONE);
      sunindextype              regular = 0;
      for (Size k = 0; k < parts_.size(); ++k)
      {
        if (!parts_[k].singular)
        {
          label[k] = regular;
          ++regular;
        }
      }
      for (sunindextype& part : part_)
      {
        if (part != NONE)
        {
          part = label[static_cast<Size>(part)];
        }
      }
      build();
      return true;
    }

    /// Factor the parts whose values changed, then the border. Return false if the matrix is singular
    bool BlockKlu::factor()
    {
      using Clock      = std::chrono::steady_clock;
      const auto start = measure_ ? Clock::now() : Clock::time_point{};
      do
      {
        parallelFor(part_order_.size(),
                    1,
                    [&](Size k)
                    {
                      Part& part    = parts_[part_order_[k]];
                      part.singular = !eliminate(part);
                    });
      } while (joinSingularParts());
      if (measure_)
        stats_.elimination += std::chrono::duration<double>(Clock::now() - start).count();

      auto& values = border_.values();
      for (Size entry = 0; entry < values.size(); ++entry)
      {
        values[entry] = 0;
        if (border_source_[entry] != NONE)
        {
          values[entry] = values_[border_source_[entry]];
        }
      }
      for (const Part& part : parts_)
      {
        // Each part has one writer inside the parallel loop. Count after it joins.
        if (measure_)
          ++(part.refactored ? stats_.factors : stats_.reused);
        for (Size entry = 0; entry < part.schur.size(); ++entry)
        {
          values[static_cast<Size>(part.schur_entry[entry])] -= part.schur[entry];
        }
      }
#ifdef GRIDKIT_ENABLE_MPI
      if (distributed_)
      {
        return distributed_->factor(border_unknowns_, border_, measure_ ? &stats_ : nullptr);
      }
#endif
      return border_unknowns_.empty() || border_.factor();
    }

    /// Consume the entire RHS before writing x, which may alias it.
    bool BlockKlu::solve(const sunrealtype* rhs, sunrealtype* x)
    {
      using Clock         = std::chrono::steady_clock;
      const auto start    = measure_ ? Clock::now() : Clock::time_point{};
      const bool sample   = batches_.empty() && GridKit::Utilities::useThreads() && parts_.size() > 1;
      const auto forParts = [&](const auto& visit)
      {
        if (batches_.empty())
        {
          parallelFor(part_order_.size(), 1, visit);
          return;
        }
        parallelFor(batches_.size() - 1,
                    1,
                    [&](Size batch)
                    {
                      for (Size k = batches_[batch]; k < batches_[batch + 1]; ++k)
                      {
                        visit(k);
                      }
                    });
      };
      forParts(
          [&](Size k)
          {
            Part& part = parts_[part_order_[k]];
            for (Size row = 0; row < part.unknowns.size(); ++row)
            {
              part.solution[row] = rhs[part.unknowns[row] - ghosts_];
            }
            const auto part_start = measure_parts_ || sample ? Clock::now() : Clock::time_point{};
            part.solved           = part.matrix.solve(part.solution.data(), 1);
            if (measure_parts_ || sample)
            {
              part.solve_seconds += std::chrono::duration<double>(Clock::now() - part_start).count();
            }
          });
      if (measure_)
        stats_.local_solve += std::chrono::duration<double>(Clock::now() - start).count();
      if (sample)
      {
        std::ranges::stable_sort(part_order_, std::greater{}, [&](Size k)
                                 { return parts_[k].solve_seconds; });
        batches_ = GridKit::Utilities::batches(part_order_.size(), [&](Size k)
                                               { return parts_[part_order_[k]].solve_seconds; });
      }
      const bool failed = std::ranges::any_of(parts_, [](const Part& part)
                                              { return !part.solved; });

      for (Size row = 0; row < border_unknowns_.size(); ++row)
      {
        // The shared residual has already been summed at its owner.
        const auto index      = border_unknowns_[row] - ghosts_;
        border_solution_[row] = index < 0 ? 0 : rhs[index];
      }
      for (const Part& part : parts_)
      {
        for (const Coupling& entry : part.to_border)
        {
          border_solution_[static_cast<Size>(part.border_rows[static_cast<Size>(entry.row)])] -= entry.value * part.solution[static_cast<Size>(entry.col)];
        }
      }
#ifdef GRIDKIT_ENABLE_MPI
      if (distributed_)
      {
        if (!distributed_->solve(border_solution_, failed, measure_ ? &stats_ : nullptr))
        {
          return false;
        }
      }
      else
#endif
          if (failed || (!border_unknowns_.empty() && !border_.solve(border_solution_.data(), 1)))
      {
        return false;
      }
      for (Size row = 0; row < border_unknowns_.size(); ++row)
      {
        const auto index = border_unknowns_[row] - ghosts_;
        if (index >= 0)
        {
          x[index] = border_solution_[row];
        }
      }

      forParts(
          [&](Size k)
          {
            Part&      part = parts_[part_order_[k]];
            const Size size = part.unknowns.size();
            for (Size row = 0; row < size; ++row)
            {
              auto value = part.solution[row];
              for (Size col = 0; col < part.border_cols.size(); ++col)
              {
                const auto border  = static_cast<Size>(part.border_cols[col]);
                value             -= part.influence[col * size + row] * border_solution_[border];
              }
              x[part.unknowns[row] - ghosts_] = value;
            }
          });
      return true;
    }
  } // namespace Sundials
} // namespace AnalysisManager
