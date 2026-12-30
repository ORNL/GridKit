/**
 * @file ContributionMap.hpp
 * @brief Group contributions by destination, preserving source order.
 */

#pragma once

#include <algorithm>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace GridKit
{
  namespace Model
  {
    template <typename IdxT, typename SourceT = IdxT>
    class ContributionMap
    {
    public:
      /// Visit the sources twice, first to count them and then to place them.
      template <typename Visit>
      void build(IdxT destinations, const Visit& visit)
      {
        offsets_.assign(destinations + 1, 0);
        visit([&](IdxT destination, const SourceT&)
              {
                if (destination >= destinations)
                {
                  throw std::out_of_range("Contribution destination outside assembly");
                }
                ++offsets_[destination+1]; });
        std::partial_sum(offsets_.begin(), offsets_.end(), offsets_.begin());
        sources_.resize(offsets_.back());

        visit([&](IdxT destination, const SourceT& source)
              { sources_[offsets_[destination]++] = source; });
        std::move_backward(offsets_.begin(), offsets_.end() - 1, offsets_.end());
        offsets_.front() = 0;
      }

      std::span<const SourceT> operator[](IdxT destination) const
      {
        if (sources_.empty())
        {
          return {};
        }
        return std::span<const SourceT>(sources_).subspan(offsets_[destination], offsets_[destination + 1] - offsets_[destination]);
      }

    private:
      std::vector<IdxT>    offsets_;
      std::vector<SourceT> sources_;
    };
  } // namespace Model
} // namespace GridKit
