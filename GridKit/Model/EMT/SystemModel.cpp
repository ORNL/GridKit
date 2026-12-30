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
      add<LineLumped<ScalarT, IdxT>>();
      add<LoadRLC<ScalarT, IdxT>>();
      add<LoadZ<ScalarT, IdxT>>();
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
      add<Transformer<ScalarT, IdxT>>();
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
    int SystemModel<scalar_type, index_type>::evaluateCooJacobians()
    {
      gather();
      for (const auto& component : components_)
      {
        const int status = component->evaluateJacobian();
        if (status != 0)
        {
          return status;
        }
      }
      return 0;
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
      const int status = evaluateCooJacobians();
      if (status != 0)
      {
        return status;
      }

      if (csr_jac_ == nullptr)
      {
        constructCsr();
      }

      auto* values = csr_jac_->getValues();
      for (IdxT entry = 0; entry < nnz(); ++entry)
      {
        RealT sum = ZERO<RealT>;
        for (const auto& [component, local] : partials_[entry])
        {
          sum += component->coo().values[local];
        }
        values[entry] = sum;
      }
      return csr_jac_->setUpdated(memory::HOST);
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
      csr_jac_ = Model::assembleSparse<RealT>(size_, size_, [&](const auto& add)
                                              { visit([&](IdxT row, IdxT column, Partial)
                                                      { add(row, column); }); });
      partials_.build(nnz(), [&](const auto& add)
                      { visit([&](IdxT row, IdxT column, Partial source)
                              { add(Model::findEntry(*csr_jac_, row, column), source); }); });
      coupling_.build(size_, [&](const auto& add)
                      {
        for (IdxT i=0; i<h_size_; ++i)
        {
          add(h_indices_.getData()[i],i);
        } });
    }

    // Available template instantiations
    template class ComponentRegistry<double, size_t>;
    template class SystemModel<double, size_t>;
  } // namespace EMT
} // namespace GridKit
