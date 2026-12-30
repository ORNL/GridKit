/**
 * @file TransformerEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT transformer instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "TransformerImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the transformer.
    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::evaluateJacobian()
    {
      using Fn               = Enzyme::Sparse::MemberFunctions;
      using Wrapper          = Enzyme::Sparse::ModelWrapper<CoreT, Fn::Residual>;
      constexpr auto inputs  = Wrapper::NUM_INPUTS;
      constexpr auto outputs = Wrapper::NUM_OUTPUTS;
      static_assert(inputs == CoreT::INPUTS && outputs == CoreT::INTERNAL + CoreT::ENDS);

      IdxT entries = 0;
      for (IdxT c = 0; c < num_cores_; ++c)
      {
        std::array<RealT, inputs> x{};
        gatherCore(c, y_.getData(), yp_.getData(), w_.getData(), x.data());
        std::array<IdxT, inputs>  columns;
        std::array<IdxT, outputs> rows;
        columns.fill(INVALID_INDEX<IdxT>);
        rows.fill(INVALID_INDEX<IdxT>);
        for (IdxT k = 0; k < numVariables(); ++k)
        {
          const auto j                 = index(k, c);
          rows[k]                      = this->f_indices_.getData()[j];
          columns[k]                   = 2 * this->y_indices_.getData()[j];
          columns[CoreT::INTERNAL + k] = columns[k] + 1;
        }
        for (IdxT k = 0; k < CoreT::ENDS; ++k)
        {
          const auto end = ends_[c][k];
          if (end != INVALID_INDEX<IdxT>)
          {
            rows[CoreT::INTERNAL + k]        = h_indices_.getData()[end];
            columns[2 * CoreT::INTERNAL + k] = 2 * w_indices_.getData()[end];
          }
        }

        std::array<IdxT, inputs * outputs>  row, col;
        std::array<RealT, inputs * outputs> values;
        IdxT                                count = 0;
        Enzyme::Sparse::DgDx<CoreT, Fn::Residual>::eval(&core_, inputs, rows.data(), columns.data(), x.data(), row.data(), col.data(), values.data(), count);
        for (IdxT j = 0; j < count; ++j)
        {
          const bool derivative = col[j] % 2 != 0;
          if (!this->setPartial(entries++, row[j], col[j] / 2, derivative ? ZERO<RealT> : values[j], derivative ? values[j] : ZERO<RealT>))
          {
            return -1;
          }
        }
      }
      if (const auto status = this->finishPartials(entries))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Transformer<double, size_t>;
  } // namespace EMT
} // namespace GridKit
