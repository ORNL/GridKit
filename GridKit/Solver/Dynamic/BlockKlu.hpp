/**
 * @file BlockKlu.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief SUNDIALS linear solver that factors the independent parts of a sparse matrix in parallel.
 */

#pragma once

#include <cstddef>
#include <vector>

#include <sundials/sundials_context.h>
#include <sundials/sundials_linearsolver.h>
#include <sundials/sundials_matrix.h>
#include <sundials/sundials_types.h>
#include <sunlinsol/sunlinsol_klu.h>

namespace AnalysisManager
{
  namespace Sundials
  {
    /// KLU factorization of a matrix with a constant CSR pattern
    class KluMatrix
    {
    public:
      KluMatrix() = default;
      ~KluMatrix();

      KluMatrix(const KluMatrix&)            = delete;
      KluMatrix& operator=(const KluMatrix&) = delete;

      /// @param[in] rows First entry of each row, then the number of entries
      /// @param[in] cols Column of each entry, ascending in each row
      void setPattern(std::vector<sunindextype> rows, std::vector<sunindextype> cols);

      sunindextype size() const
      {
        return static_cast<sunindextype>(rows_.size()) - 1;
      }

      std::vector<sunrealtype>& values()
      {
        return values_;
      }

      const std::vector<sunindextype>& rows() const
      {
        return rows_;
      }

      const std::vector<sunindextype>& cols() const
      {
        return cols_;
      }

      bool factored() const
      {
        return numeric_ != nullptr;
      }

      std::size_t fill() const
      {
        return numeric_ ? static_cast<std::size_t>(numeric_->lnz) + static_cast<std::size_t>(numeric_->unz) : 0;
      }

      std::size_t peakBytes() const
      {
        return common_.mempeak;
      }

      bool factor();
      bool solve(sunrealtype* b, sunindextype count);

    private:
      void clear();

      std::vector<sunindextype> rows_{0};
      std::vector<sunindextype> cols_;
      std::vector<sunrealtype>  values_;
      sun_klu_symbolic*         symbolic_{nullptr};
      sun_klu_numeric*          numeric_{nullptr};
      sun_klu_common            common_{};
    };

    /// Limits of the parts of a `BlockKlu`
    struct PartLimits
    {
      sunindextype size{1 << 18};     ///< Most unknowns, whose solution then stays in a cache of 2 MiB
      sunindextype smallest{1 << 10}; ///< Fewest unknowns, below which the border solves them faster
      sunindextype interface{8};      ///< Most border unknowns, each of which costs a solve and a vector of the part
    };

    /**
     * @brief Direct solver of a sparse system with parts that few unknowns connect.
     *
     * A physical interface separates the connected components. Without one,
     * the elimination tree of the pattern gives the parts as its largest
     * subtrees that touch no more than a few of the other unknowns, the
     * border. With D the matrix of a part, E and F its entries in the columns
     * and rows of the border and C the matrix of the border, the border solves
     * C - sum F D^-1 E. The parts are independent, so each thread factors and
     * solves its own.
     *
     * Without an interface, a system with fewer unknowns than the largest part has no parts, and is
     * factored by KLU as a whole.
     */
    class BlockKlu
    {
    public:
      /// Linear solver for a matrix whose values stay at `values`
      static SUNLinearSolver create(
          std::vector<sunindextype> rows, std::vector<sunindextype> cols, const sunrealtype* values, SUNContext context, PartLimits limits = {}, std::vector<sunindextype> interface = {});

      /// Matrix without content, since the solver reads the values where the model has them
      static SUNMatrix createMatrix(SUNContext context);

      struct Stats
      {
        std::size_t factors{}, reused{};
        double      elimination{};
      };

      static Stats stats(SUNLinearSolver solver);

      struct Cost
      {
        sunindextype first;
        std::size_t  fill, bytes;
        double       solve_seconds;
      };

      static void              measure(SUNLinearSolver solver);
      static std::vector<Cost> costs(SUNLinearSolver solver);

      /// Number of parts of the matrix of `solver`, which `create` returned
      static std::size_t numParts(SUNLinearSolver solver);

    private:
      static constexpr sunindextype NONE = -1;

      /// Entry between a part and the border
      struct Coupling
      {
        sunindextype row;    ///< Unknown of the part, or index in `border_rows`
        sunindextype col;    ///< Index in `border_cols`, or unknown of the part
        sunindextype source; ///< Entry of the matrix
        sunrealtype  value;
      };

      struct Part
      {
        KluMatrix                 matrix;
        std::vector<sunindextype> unknowns;    ///< Unknown of each row and column
        std::vector<sunindextype> source;      ///< Matrix entry of each value
        std::vector<Coupling>     to_border;   ///< F
        std::vector<Coupling>     from_border; ///< E
        std::vector<sunindextype> border_rows; ///< Border unknowns in the rows of F
        std::vector<sunindextype> border_cols; ///< Border unknowns in the columns of E
        std::vector<sunrealtype>  influence;   ///< D^-1 E, by column
        std::vector<sunrealtype>  schur;       ///< F D^-1 E, by column
        std::vector<sunindextype> schur_entry; ///< Border matrix entry of each value of `schur`
        std::vector<sunrealtype>  solution;
        bool                      refactored{};
        bool                      singular{false};
        bool                      solved{true};
        double                    solve_seconds{};
      };

      BlockKlu(std::vector<sunindextype> rows, std::vector<sunindextype> cols, const sunrealtype* values, PartLimits limits, const std::vector<sunindextype>& interface);

      std::vector<sunindextype> partition() const;
      std::vector<sunindextype> partition(const std::vector<sunindextype>& interface) const;
      void                      build();
      void                      buildBorder();
      bool                      eliminate(Part& part) const;
      bool                      joinSingularParts();
      bool                      factor();
      bool                      solve(const sunrealtype* rhs, sunrealtype* x);

      std::vector<sunindextype> rows_; ///< First entry of each row, then the number of entries
      std::vector<sunindextype> cols_;
      const sunrealtype*        values_;
      PartLimits                limits_;
      bool                      measure_{false};
      Stats                     stats_;

      std::vector<sunindextype> part_;  ///< Part of each unknown, or NONE in the border
      std::vector<sunindextype> local_; ///< Row of each unknown in the matrix of its part or of the border
      std::vector<Part>         parts_;
      std::vector<std::size_t>  part_order_; ///< Parts by size, the largest first

      KluMatrix                 border_;
      std::vector<sunindextype> border_unknowns_;
      std::vector<sunindextype> border_source_; ///< Matrix entry of each border value, or NONE
      std::vector<sunrealtype>  border_solution_;
    };
  } // namespace Sundials
} // namespace AnalysisManager
