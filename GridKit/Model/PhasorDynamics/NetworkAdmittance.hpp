#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Complex bus admittance matrix of the constant network elements.
     *
     * Rows are the buses that own a residual slice. Entries are interleaved
     * (g, b) pairs; each acts on the (Vr, Vi) slice of its column bus.
     */
    template <typename scalar_type, typename index_type>
    class NetworkAdmittance
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using StampT  = AdmittanceStamp<RealT, IdxT>;

      /**
       * @brief Assemble CSR storage from unordered stamps, summing duplicates.
       *
       * @param[in,out] stamps     - Stamps to assemble; reordered in place.
       * @param[in]     row_offset - Global residual index of each row bus's Ir
       *                             entry, ascending.
       */
      void assemble(std::vector<StampT>& stamps, std::vector<IdxT> row_offset)
      {
        row_offset_ = std::move(row_offset);
        row_ptr_.assign(row_offset_.size() + 1, IdxT{0});
        col_.clear();
        gb_.clear();

        for (auto& stamp : stamps)
        {
          const auto it = std::lower_bound(row_offset_.begin(), row_offset_.end(), stamp.row);
          if (it == row_offset_.end() || *it != stamp.row)
          {
            throw std::invalid_argument("NetworkAdmittance: stamp row is not a bus residual");
          }
          stamp.row = static_cast<IdxT>(it - row_offset_.begin());
        }

        std::sort(stamps.begin(),
                  stamps.end(),
                  [](const StampT& a, const StampT& b)
                  {
                    if (a.row != b.row)
                    {
                      return a.row < b.row;
                    }
                    return a.col < b.col;
                  });

        for (std::size_t i = 0; i < stamps.size(); ++i)
        {
          if (i > 0 && stamps[i].row == stamps[i - 1].row && stamps[i].col == stamps[i - 1].col)
          {
            gb_[gb_.size() - 2] += stamps[i].g;
            gb_[gb_.size() - 1] += stamps[i].b;
            continue;
          }
          col_.push_back(stamps[i].col);
          gb_.push_back(stamps[i].g);
          gb_.push_back(stamps[i].b);
          ++row_ptr_[static_cast<std::size_t>(stamps[i].row) + 1];
        }

        for (std::size_t r = 0; r < row_offset_.size(); ++r)
        {
          row_ptr_[r + 1] += row_ptr_[r];
        }
      }

      /// Add each row bus's network current to its current balance.
      void addCurrents(const ScalarT* y, ScalarT* f) const
      {
        const auto num_rows = row_offset_.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t r = 0; r < num_rows; ++r)
        {
          ScalarT ir{0.0};
          ScalarT ii{0.0};

          const auto end = static_cast<std::size_t>(row_ptr_[r + 1]);
          for (auto k = static_cast<std::size_t>(row_ptr_[r]); k < end; ++k)
          {
            const auto    c  = static_cast<std::size_t>(col_[k]);
            const ScalarT vr = y[c];
            const ScalarT vi = y[c + 1];
            const RealT   g  = gb_[2 * k];
            const RealT   b  = gb_[2 * k + 1];

            ir += g * vr - b * vi;
            ii += b * vr + g * vi;
          }

          const auto row  = static_cast<std::size_t>(row_offset_[r]);
          f[row]         += ir;
          f[row + 1]     += ii;
        }
      }

    private:
      std::vector<IdxT>  row_offset_;
      std::vector<IdxT>  row_ptr_;
      std::vector<IdxT>  col_;
      std::vector<RealT> gb_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
