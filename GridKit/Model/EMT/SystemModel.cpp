/**
 * @file SystemModel.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system Jacobian assembled from the component Jacobians.
 */

#include <algorithm>
#include <memory>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/EMT/Component/Converter/Mmc/Mmc.hpp>
#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributed.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/Component/Switch/Switch.hpp>

#ifdef GRIDKIT_ENABLE_ENZYME
#include <GridKit/Model/EMT/Component/Controller/CurrentControl/CurrentControl.hpp>
#include <GridKit/Model/EMT/Component/Controller/DcLinkControl/DcLinkControl.hpp>
#include <GridKit/Model/EMT/Component/Controller/DcPowerControl/DcPowerControl.hpp>
#include <GridKit/Model/EMT/Component/Controller/Esdc1a/Esdc1a.hpp>
#include <GridKit/Model/EMT/Component/Controller/Esst1a/Esst1a.hpp>
#include <GridKit/Model/EMT/Component/Controller/Esst4b/Esst4b.hpp>
#include <GridKit/Model/EMT/Component/Controller/Exst1Pti/Exst1Pti.hpp>
#include <GridKit/Model/EMT/Component/Controller/GastPti/GastPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ggov1/Ggov1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Hygov/Hygov.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeeg1/Ieeeg1.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeest/Ieeest.hpp>
#include <GridKit/Model/EMT/Component/Controller/Ieeet1/Ieeet1.hpp>
#include <GridKit/Model/EMT/Component/Controller/MmcControl/MmcControl.hpp>
#include <GridKit/Model/EMT/Component/Controller/Mppt/Mppt.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reeca/Reeca.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reecb/Reecb.hpp>
#include <GridKit/Model/EMT/Component/Controller/Repca/Repca.hpp>
#include <GridKit/Model/EMT/Component/Controller/SexsPti/SexsPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Tgov1/Tgov1.hpp>
#include <GridKit/Model/EMT/Component/Converter/Bridge/Bridge.hpp>
#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDc.hpp>
#include <GridKit/Model/EMT/Component/Converter/MmcAverage/MmcAverage.hpp>
#include <GridKit/Model/EMT/Component/Converter/Regca/Regca.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQ.hpp>
#include <GridKit/Model/EMT/Component/Source/Battery/Battery.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/Machine.hpp>
#include <GridKit/Model/EMT/Component/Source/PvArray/PvArray.hpp>
#include <GridKit/Model/EMT/Component/Transformer/Transformer.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/Pll.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/Pmu.hpp>
#endif

#include <GridKit/Model/SparseAssembly.hpp>

#include "SystemModelImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Register the built-in devices once for each evaluator type.
    template <typename scalar_type, typename index_type>
    ComponentRegistry<scalar_type, index_type>::ComponentRegistry()
    {
      add<LineDistributed<ScalarT, IdxT>>();
      add<LineLumped<ScalarT, IdxT>>(Storage::network);
      add<LoadRLC<ScalarT, IdxT>>(Storage::network);
      add<LoadZ<ScalarT, IdxT>>(Storage::network);
      add<Mmc<ScalarT, IdxT>>();
      add<Switch<ScalarT, IdxT>>();
      add<VoltageSource<ScalarT, IdxT>>();
#ifdef GRIDKIT_ENABLE_ENZYME
      add<Battery<ScalarT, IdxT>>();
      add<Bridge<ScalarT, IdxT>>();
      add<CurrentControl<ScalarT, IdxT>>();
      add<DcDc<ScalarT, IdxT>>();
      add<DcLinkControl<ScalarT, IdxT>>();
      add<DcPowerControl<ScalarT, IdxT>>();
      add<Esdc1a<ScalarT, IdxT>>();
      add<Esst1a<ScalarT, IdxT>>();
      add<Esst4b<ScalarT, IdxT>>();
      add<Exst1Pti<ScalarT, IdxT>>();
      add<GastPti<ScalarT, IdxT>>();
      add<Ggov1<ScalarT, IdxT>>();
      add<Hygov<ScalarT, IdxT>>();
      add<Ieeeg1<ScalarT, IdxT>>();
      add<Ieeest<ScalarT, IdxT>>();
      add<Ieeet1<ScalarT, IdxT>>();
      add<LoadPQ<ScalarT, IdxT>>();
      add<Machine<ScalarT, IdxT>>();
      add<MmcAverage<ScalarT, IdxT>>();
      add<MmcControl<ScalarT, IdxT>>();
      add<Mppt<ScalarT, IdxT>>();
      add<Pll<ScalarT, IdxT>>();
      add<Pmu<ScalarT, IdxT>>();
      add<PvArray<ScalarT, IdxT>>();
      add<Reeca<ScalarT, IdxT>>();
      add<Reecb<ScalarT, IdxT>>();
      add<Regca<ScalarT, IdxT>>();
      add<Repca<ScalarT, IdxT>>();
      add<SexsPti<ScalarT, IdxT>>();
      add<Tgov1<ScalarT, IdxT>>();
      add<Transformer<ScalarT, IdxT>>(Storage::network);
#endif
    }

    template <typename scalar_type, typename index_type>
    ComponentRegistry<scalar_type, index_type>&
    ComponentRegistry<scalar_type, index_type>::instance()
    {
      static ComponentRegistry registry;
      return registry;
    }

    /**
     * @brief Evaluate the COO Jacobians of the devices, including bus coupling terms.
     *
     * @return The first nonzero status, or 0 on success.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateCooJacobians(View y, View yp)
    {
      gather(y, yp);
      return evaluateComponents(
          [&](ComponentT& device)
          {
            Trial trial(device, y, yp, nullptr);
            return device.evaluateJacobian();
          });
    }

    /**
     * @brief Evaluate system Jacobian using component-level Jacobians.
     *
     * The first evaluation constructs the CSR matrix. Later evaluations
     * accumulate the contributions into its values.
     *
     * @return 0 on success
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateJacobian()
    {
      const auto status = evaluateJacobianAt(y_.getData(), yp_.getData(), nullptr);
      if (status != 0)
      {
        return status;
      }
      return csr_jac_->setUpdated(memory::HOST);
    }

    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateJacobianAt(View y, View yp, ScalarT* values)
    {
      const int status = evaluateCooJacobians(y, yp);
      if (status != 0)
      {
        return status;
      }

      if (csr_jac_ == nullptr)
      {
        constructCsr();
      }

      if (!values)
      {
        values = csr_jac_->getValues();
      }
      Utilities::forEachBlock(nnz(),
                              [&](IdxT first, IdxT last)
                              {
                                for (IdxT entry = first; entry < last; ++entry)
                                {
                                  RealT sum = !linear_y_.empty() ? linear_y_[entry] + this->alpha_ * linear_yp_[entry] : ZERO<RealT>;
                                  for (const auto& [component, local] : partials_[entry])
                                  {
                                    sum += component->coo().values[local];
                                  }
                                  values[entry] = sum;
                                }
                              });
      Utilities::forEachBlock(saturations_.size(),
                              [&](size_t first, size_t last)
                              {
                                for (size_t i = first; i < last; ++i)
                                {
                                  const auto& term    = saturations_[i];
                                  values[term.entry] += term.scale * term.curve.addedSlope(y[term.variable]);
                                }
                              });
      return 0;
    }

    /// Resolve each local partial once and retain component order within a destination.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::constructCsr()
    {
      const auto visit = [this](const auto& add)
      {
        for (const auto& component : components_)
        {
          for (IdxT i = 0; i < component->nnz(); ++i)
          {
            add(component->coo().rows[i], component->coo().columns[i], Partial{component.get(), i});
          }
        }
      };
      csr_jac_         = Model::assembleSparse<RealT>(size_, size_, [&](const auto& add)
                                              { visit([&](IdxT row, IdxT column, Partial)
                                                      { add(row, column); });
      for (const auto& stamp:stamps_) add(IdxT{stamp.row},IdxT{stamp.column}); });
      // Keep rows together, with roughly one block of coefficients per job.
      const auto* rows = csr_jac_->getRowData();
      row_blocks_.clear();
      interior_blocks_ = 0;
      IdxT first       = 0;
      for (IdxT i = 1; i < size_; ++i)
      {
        if (rows[i] - rows[first] >= Utilities::BLOCK_SIZE)
        {
          row_blocks_.push_back({first, i});
          first = i;
        }
      }
      row_blocks_.push_back({first, size_});
      if (!stamps_.empty())
      {
        linear_y_.assign(nnz(), ZERO<RealT>);
        linear_yp_.assign(nnz(), ZERO<RealT>);
        for (const auto& stamp : stamps_)
        {
          const auto entry   = Model::findEntry(*csr_jac_, IdxT{stamp.row}, IdxT{stamp.column});
          linear_y_[entry]  += stamp.value;
          linear_yp_[entry] += stamp.rate;
        }
        for (auto& term : saturations_)
        {
          term.entry            = Model::findEntry(*csr_jac_, term.row, term.variable);
          linear_y_[term.entry] = term.scale;
        }
      }

      partials_.build(components_.empty() ? 0 : nnz(), [&](const auto& add)
                      { visit([&](IdxT row, IdxT column, Partial source)
                              { add(Model::findEntry(*csr_jac_, row, column), source); }); });
      coupling_.build(h_size_ ? size_ : 0, [&](const auto& add)
                      {
        for (IdxT i=0; i<h_size_; ++i)
        {
          add(h_indices_.getData()[i],i);
        } });
    }

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::stamp(ComponentT& device, const std::string& label)
    {
      if (device.allocate() != 0 || !device.verify().errors().empty())
      {
        throw std::invalid_argument("Invalid network device " + label);
      }
      const auto offset = size_;
      device.setIndexOffset(offset);
      if (device.setIndices() != 0 || device.initialize() != 0 || device.setAbsoluteTolerance(ONE<RealT>) != 0 || device.evaluateJacobian() != 0)
      {
        throw std::invalid_argument("Cannot initialize " + label);
      }
      for (IdxT j = 0; j < device.size(); ++j)
      {
        initial_.push_back({offset + j, device.y().getData()[j], device.yp().getData()[j], device.absoluteTolerance().getData()[j]});
      }
      for (IdxT j = 0; j < device.nnz(); ++j)
      {
        const auto row = device.coo().rows[j], col = device.coo().columns[j];
        if (!std::in_range<uint32_t>(row) || !std::in_range<uint32_t>(col))
        {
          throw std::overflow_error("Local EMT stamp index exceeds 32 bits");
        }
        stamps_.push_back({static_cast<uint32_t>(row), static_cast<uint32_t>(col), device.coo().dfdy[j], device.coo().dfdyp[j]});
      }
#ifdef GRIDKIT_ENABLE_ENZYME
      if (auto* transformer = dynamic_cast<Transformer<ScalarT, IdxT>*>(&device))
      {
        transformer->appendSaturations(saturations_);
      }
#endif
    }

#ifdef GRIDKIT_ENABLE_MPI
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::setExchange(Parallel::Exchange& exchange)
    {
      exchange_ = &exchange;
      if (linear_y_.empty())
        return;

      // The sparsity pattern is fixed. Only the blocks reading a ghost need to wait.
      const auto* rows        = csr_jac_->getRowData();
      const auto* columns     = csr_jac_->getColData();
      const auto  ghosts      = exchange.ghosts();
      const auto  independent = [&](const RowBlock& block)
      {
        return !ghosts || std::none_of(columns + rows[block.first], columns + rows[block.last], [ghosts](IdxT col)
                                       { return col < ghosts; });
      };
      const auto boundary = std::stable_partition(row_blocks_.begin(), row_blocks_.end(), independent);
      interior_blocks_    = static_cast<size_t>(boundary - row_blocks_.begin());
    }
#endif

    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::linearResidual(View y, View yp, View f, const std::function<void()>& wait) const
    {
      const auto* rows     = csr_jac_->getRowData();
      const auto* columns  = csr_jac_->getColData();
      const auto  evaluate = [&](size_t first, size_t last)
      {
        if (first == last)
          return;
        const auto blockResidual = [&](size_t i)
        {
          const auto block = row_blocks_[first + i];
          for (IdxT row = block.first; row < block.last; ++row)
          {
            RealT sum = ZERO<RealT>;
            for (IdxT entry = rows[row]; entry < rows[row + 1]; ++entry)
            {
              const auto col  = columns[entry];
              sum            += linear_y_[entry] * y[col] + linear_yp_[entry] * yp[col];
            }
            f[row] = sum;
          }
        };
        Utilities::staticFor(last - first, blockResidual);
      };
      if (wait)
      {
        evaluate(0, interior_blocks_);
        wait();
      }
      evaluate(wait ? interior_blocks_ : 0, row_blocks_.size());
      Utilities::forEachBlock(saturations_.size(),
                              [&](size_t first, size_t last)
                              {
                                for (size_t i = first; i < last; ++i)
                                {
                                  const auto& term  = saturations_[i];
                                  const RealT psi   = y[term.variable];
                                  f[term.row]      += term.scale * (term.curve.value(psi) - psi);
                                }
                              });
    }

    // Available template instantiations
    template class ComponentRegistry<double, size_t>;
    template class SystemModel<double, size_t>;
  } // namespace EMT
} // namespace GridKit
