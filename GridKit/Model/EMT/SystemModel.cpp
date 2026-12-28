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

      RealT* vals = csr_jac_->getValues();
      std::fill_n(vals, nnz(), ZERO<RealT>);

      const IdxT* csr = map_to_csr_.data();
      for (const auto& component : components_)
      {
        for (const auto value : component->coo().values)
        {
          vals[*csr++] += value;
        }
      }

      return csr_jac_->setUpdated(memory::HOST);
    }

    /// Sort and deduplicate the COO entries into the CSR pattern, and map each entry to its value.
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::constructCsr()
    {
      IdxT nnz_dup = 0;
      for (const auto& component : components_)
      {
        nnz_dup += component->nnz();
      }

      // The COO matrix takes ownership
      IdxT*  rows_dup = new IdxT[nnz_dup];
      IdxT*  cols_dup = new IdxT[nnz_dup];
      RealT* vals_dup = new RealT[nnz_dup]{};

      IdxT first = 0;
      for (const auto& component : components_)
      {
        const auto& coo = component->coo();
        std::ranges::copy(coo.rows, rows_dup + first);
        std::ranges::copy(coo.columns, cols_dup + first);
        first += component->nnz();
      }
      CooMatrixT jac(size_, size_, nnz_dup, &rows_dup, &cols_dup, &vals_dup);

      IdxT*      row_ptrs = jac.getCsrRowData();
      const IdxT count    = jac.getNnz();

      IdxT*  cols = new IdxT[count];
      RealT* vals = new RealT[count]{};
      std::copy_n(jac.getColData(), count, cols);
      csr_jac_ = std::make_unique<CsrMatrixT>(size_, size_, count, &row_ptrs, &cols, &vals);

      const IdxT* map_to_sorted = jac.getMapToSorted();
      const IdxT* map_to_dedup  = jac.getMapToDeduplicated();
      map_to_csr_.resize(nnz_dup);
      for (IdxT i = 0; i < nnz_dup; ++i)
      {
        map_to_csr_[map_to_sorted[i]] = map_to_dedup[i];
      }
    }

    // Available template instantiations
    template class ComponentRegistry<double, size_t>;
    template class SystemModel<double, size_t>;
  } // namespace EMT
} // namespace GridKit
