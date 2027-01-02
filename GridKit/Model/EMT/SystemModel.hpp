/**
 * @file SystemModel.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system model.
 */

#pragma once

#include <iostream>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include <GridKit/Model/EMT/BusBase.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/StateData.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace Model
  {
    template <typename scalar_type>
    class VariableMonitorController;
  }

  namespace EMT
  {
    /**
     * @brief EMT system of buses and devices
     *
     * Each bus owns its phase voltages and current balances. Devices publish
     * their variables through signals. The index maps define `gather` and
     * `scatter`.
     */
    template <typename scalar_type, typename index_type>
    class SystemModel : public Component<scalar_type, index_type>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::time_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::h_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::tag_;
      using Component<scalar_type, index_type>::w_tag_;
      using Component<scalar_type, index_type>::y_indices_;
      using Component<scalar_type, index_type>::f_indices_;
      using Component<scalar_type, index_type>::w_indices_;
      using Component<scalar_type, index_type>::h_indices_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Component<ScalarT, IdxT>::RealT;
      using CsrMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CsrMatrixT;
      using CooMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CooMatrixT;
      using ModelDataT = SystemModelData<RealT, IdxT>;
      using BusT       = BusBase<ScalarT, IdxT>;
      using ComponentT = Component<ScalarT, IdxT>;
      using MonitorT   = Model::VariableMonitorController<ScalarT>;

    public:
      explicit SystemModel(const ModelDataT& data);
      ~SystemModel() override;

      void applyState(const StateData<RealT, IdxT>& state);

      int allocate() override;
      int initialize() override;

      Model::ConfigurationChecks verify() const override;
      int                        setIndices() override;
      void                       setSystemBase(RealT freq, RealT va) override;

      const Model::VariableMonitorBase* getMonitor() const override;

      void initializeMonitor();
      int  addMonitorSink(const Model::MonitorSpec& spec, std::ostream& os = std::cout);
      void startMonitor() override;
      void stopMonitor() override;
      bool monitoring() const override;
      void printMonitoredVariables() const override;

      int tagDifferentiable() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateResidual() override;
      int evaluateJacobian() override;

      IdxT nnz() override
      {
        return csr_jac_ ? csr_jac_->getNnz() : 0;
      }

      CsrMatrixT* getCsrJacobian() const override
      {
        return csr_jac_.get();
      }

      void updateTime(RealT t, RealT a) override;

      /// New values for an open signal input at an event.
      struct InputChange
      {
        std::string        label;
        std::string        input;
        std::vector<RealT> values;
      };

      /// Set a group of open inputs. Return true if a jump requires consistent initial conditions.
      bool set(std::span<const InputChange> changes);
      bool set(const std::string& label, const std::string& input, const std::vector<RealT>& values);

      IdxT sizeRoots() override;
      int  evaluateRoots(const ScalarT* y, RealT* roots) override;
      void applyRoots(const std::vector<bool>& crossed) override;

      BusT*       getBus(IdxT bus_id) const;
      ComponentT* getComponent(const std::string& label) const;

    private:
      void computeSize();
      int  bindChildren();
      void gather();
      void scatter();
      int  assembleResidual();
      int  checkInitialResidual();
      int  evaluateCooJacobians();
      void constructCsr();

      bool state_rejected_{false};
      bool initialized_{false};

      std::vector<std::unique_ptr<BusT>>       buses_;
      std::vector<std::unique_ptr<ComponentT>> components_;
      std::vector<ComponentIdentity>           component_ids_;

      std::map<IdxT, BusT*>              buses_by_id_;
      std::map<std::string, ComponentT*> devices_;

      std::unique_ptr<CsrMatrixT>                csr_jac_;
      Signals::SignalConnectorSet<ScalarT, IdxT> signals_;

      std::map<IdxT, IdxT> pending_openings_; ///< Command in w to current in y, one per waiting phase

      std::vector<IdxT> map_to_csr_; ///< CSR value of each COO entry, in component order

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
